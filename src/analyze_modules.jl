"""
Do simple gene module analysis.
"""
module AnalyzeModules

export compute_matrix_of_cells_dispersion_per_metacell_per_module!
export compute_matrix_of_n_genes_per_module_per_block!
export compute_stats_of_euclidean_modules_cells_distance_per_metacell!
export compute_stats_of_linear_fraction_in_environment_cells_per_module_per_block!
export compute_stats_of_linear_fraction_in_neighborhood_cells_per_module_per_block!
export compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!
export compute_vector_of_n_modules_per_block!

using Base.Threads
using DataAxesFormats
using Distances
using LinearAlgebra
using Random
using SparseArrays
using StatsBase
using TanayLabUtilities

using ..AnalyzeCells
using ..AnalyzeMetacells
using ..Contracts
using ..Defaults

import ..AnalyzeCells.indices_of_positive_entries
import ..AnalyzeCells.indices_where
import ..AnalyzeCells.items_per_batch_by_bytes
import ..AnalyzeCells.sum_cell_UMIs_per_position!
import ..Contracts.require_sparse_matrix
import Random.default_rng
import SparseArrays.AbstractSparseMatrixCSC

# Needed because of JET:
import Metacells.Contracts.block_axis
import Metacells.Contracts.cell_axis
import Metacells.Contracts.gene_axis
import Metacells.Contracts.matrix_of_cells_dispersion_per_metacell_per_module
import Metacells.Contracts.matrix_of_is_found_per_module_per_block
import Metacells.Contracts.matrix_of_is_in_environment_per_metacell_per_block
import Metacells.Contracts.matrix_of_is_in_neighborhood_per_block_per_block
import Metacells.Contracts.matrix_of_mean_linear_fraction_in_environment_cells_per_module_per_block
import Metacells.Contracts.matrix_of_mean_linear_fraction_in_neighborhood_cells_per_module_per_block
import Metacells.Contracts.matrix_of_module_per_gene_per_block
import Metacells.Contracts.matrix_of_n_genes_per_module_per_block
import Metacells.Contracts.matrix_of_std_linear_fraction_in_environment_cells_per_module_per_block
import Metacells.Contracts.matrix_of_std_linear_fraction_in_neighborhood_cells_per_module_per_block
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_cell
import Metacells.Contracts.metacell_axis
import Metacells.Contracts.module_axis
import Metacells.Contracts.tensor_of_mean_cells_z_score_per_block_per_module_per_metacell
import Metacells.Contracts.vector_of_block_per_metacell
import Metacells.Contracts.vector_of_mean_euclidean_modules_cells_distance_per_metacell
import Metacells.Contracts.vector_of_metacell_modules_z_score_per_cell
import Metacells.Contracts.vector_of_metacell_per_cell
import Metacells.Contracts.vector_of_n_cells_per_metacell
import Metacells.Contracts.vector_of_n_modules_per_block
import Metacells.Contracts.vector_of_n_neighborhood_cells_per_block
import Metacells.Contracts.vector_of_std_euclidean_modules_cells_distance_per_metacell
import Metacells.Contracts.vector_of_total_neighborhood_UMIs_per_block
import Metacells.Contracts.vector_of_total_UMIs_per_cell

# The number of points whose dot products with all the points of a group are computed by one matrix product.
const PUNCTUATED_PANEL_WIDTH = 64

# How many times the rounding error of a squared distance a variance of distances must exceed to count as nonzero.
const PUNCTUATED_VARIANCE_ROUNDING_FACTOR = 1e3

# A `variance` of distances, floored at their rounding error (`PUNCTUATED_VARIANCE_ROUNDING_FACTOR` times `eps` times
# the `max_squared_distance`, which includes the distance of the point being scored). A z score divided by its square
# root is then about 0 for a difference that is only rounding, and large but finite for a real one. It is zero only if
# all the distances are zero, that is, all the points are identical.
function floored_distance_variance(variance::Real, max_squared_distance::Real)::Float64
    return max(Float64(variance), PUNCTUATED_VARIANCE_ROUNDING_FACTOR * eps(Float64) * Float64(max_squared_distance))
end

# Reusable buffers for `compute_punctuated_distance_z_score_per_point!`, for groups of up to `max_n_points` points with
# up to `max_n_dims` dimensions.
struct PunctuatedDistanceBuffers
    center_per_dim::Vector{Float64}
    offset_per_dim_per_point::Vector{Float64}
    squared_offset_per_point::Vector{Float64}
    dot_per_point_per_panel_point::Vector{Float64}
end

function PunctuatedDistanceBuffers(; max_n_dims::Integer, max_n_points::Integer)::PunctuatedDistanceBuffers
    return PunctuatedDistanceBuffers(
        Vector{Float64}(undef, max_n_dims),
        Vector{Float64}(undef, max_n_dims * max_n_points),
        Vector{Float64}(undef, max_n_points),
        Vector{Float64}(undef, max_n_points * min(max_n_points, PUNCTUATED_PANEL_WIDTH)),
    )
end

"""
    function compute_vector_of_n_modules_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_n_modules_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput), module_axis(RequiredInput)],
    data = [matrix_of_is_found_per_module_per_block(RequiredInput), vector_of_n_modules_per_block(CreatedOutput)],
) function compute_vector_of_n_modules_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_n_modules_per_block = daf["@ module @ block :: is_found >- Sum type UInt32"]
    @barrier daf::DafWriter begin
        n_modules_per_block = stored_n_modules_per_block.array
        set_vector!(daf, "block", "n_modules", n_modules_per_block; overwrite)
        @debug "Mean found modules per block: $(mean(n_modules_per_block))" _group = :mcs_results
    end
    return nothing
end

"""
    function compute_matrix_of_n_genes_per_module_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_n_genes_per_module_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput), module_axis(RequiredInput), gene_axis(RequiredInput)],
    data = [matrix_of_module_per_gene_per_block(RequiredInput), matrix_of_n_genes_per_module_per_block(CreatedOutput)],
) function compute_matrix_of_n_genes_per_module_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    n_modules = axis_length(daf, "module")
    n_blocks = axis_length(daf, "block")

    n_genes_per_module_per_block = Matrix{UInt32}(undef, n_modules, n_blocks)
    stored_module_index_per_gene_per_block = get_query(daf, "@ gene @ block :: module ?? 0 : index")

    @barrier begin
        module_index_per_gene_per_block = stored_module_index_per_gene_per_block.array
        parallel_loop_wo_rng(
            1:n_blocks;
            progress = DebugProgress(n_blocks; group = :mcs_loops, desc = "n_genes_per_module_per_block"),
        ) do block_index
            @views module_index_per_gene = module_index_per_gene_per_block[:, block_index]
            @views n_genes_per_module = n_genes_per_module_per_block[:, block_index]
            fill!(n_genes_per_module, 0)
            for module_index in module_index_per_gene
                if module_index > 0
                    n_genes_per_module[module_index] += 1
                end
            end
            return nothing
        end
    end

    set_matrix!(daf, "module", "block", "n_genes", bestify(n_genes_per_module_per_block); overwrite)
    @debug "Mean genes per found module: $(mean(filter(!iszero, n_genes_per_module_per_block)))" _group = :mcs_results

    return nothing
end

"""
    compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!(
        daf::DafWriter;
        std_UMIs_regularization::AbstractFloat = $(DEFAULT.std_UMIs_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`tensor_of_mean_cells_z_score_per_block_per_module_per_metacell`](@ref). The z-score of each cell is
computed the same way sharpening computes it. That is, it is relative to the mean and standard deviation of the block's
environment cells, regularized by `std_UMIs_regularization`. This regularization is given in UMIs, and is converted to a
linear fraction using the mean total UMIs of the cells in the block's neighborhood.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [
        block_axis(RequiredInput),
        metacell_axis(RequiredInput),
        module_axis(RequiredInput),
        gene_axis(RequiredInput),
        cell_axis(RequiredInput),
    ],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_module_per_gene_per_block(RequiredInput),
        matrix_of_is_found_per_module_per_block(RequiredInput),
        vector_of_n_modules_per_block(RequiredInput),
        matrix_of_mean_linear_fraction_in_environment_cells_per_module_per_block(RequiredInput),
        matrix_of_std_linear_fraction_in_environment_cells_per_module_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        vector_of_total_neighborhood_UMIs_per_block(RequiredInput),
        vector_of_n_neighborhood_cells_per_block(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        tensor_of_mean_cells_z_score_per_block_per_module_per_metacell(CreatedOutput),
    ],
) function compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!(
    daf::DafWriter;
    std_UMIs_regularization::AbstractFloat = 2.0,
    overwrite::Bool = false,
)::Nothing
    @assert std_UMIs_regularization > 0
    n_metacells = axis_length(daf, "metacell")
    n_blocks = axis_length(daf, "block")
    n_modules = axis_length(daf, "module")
    name_per_block = axis_vector(daf, "block")

    stored_block_index_per_metacell = get_query(daf, "@ metacell : block : index")
    stored_metacell_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : index")
    stored_module_index_per_gene_per_block = get_query(daf, "@ gene @ block :: module ?? 0 : index")
    stored_is_found_per_module_per_block = get_matrix(daf, "module", "block", "is_found")
    stored_n_modules_per_block = get_vector(daf, "block", "n_modules")
    stored_mean_linear_fraction_in_environment_cells_per_module_per_block =
        get_matrix(daf, "module", "block", "mean_linear_fraction_in_environment_cells")
    stored_std_linear_fraction_in_environment_cells_per_module_per_block =
        get_matrix(daf, "module", "block", "std_linear_fraction_in_environment_cells")
    stored_is_in_neighborhood_per_other_block_per_base_block = get_matrix(daf, "block", "block", "is_in_neighborhood")
    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    stored_total_UMIs_per_cell = get_vector(daf, "cell", "total_UMIs")
    std_fraction_regularization_per_block = compute_std_fraction_regularization_per_block(daf; std_UMIs_regularization)

    @barrier daf::DafWriter begin
        block_index_per_metacell = stored_block_index_per_metacell.array
        metacell_index_per_cell = stored_metacell_index_per_cell.array
        module_index_per_gene_per_block = stored_module_index_per_gene_per_block.array
        is_found_per_module_per_block = plain_array(stored_is_found_per_module_per_block)
        n_modules_per_block = plain_array(stored_n_modules_per_block)
        mean_linear_fraction_in_environment_cells_per_module_per_block =
            plain_array(stored_mean_linear_fraction_in_environment_cells_per_module_per_block)
        std_linear_fraction_in_environment_cells_per_module_per_block =
            plain_array(stored_std_linear_fraction_in_environment_cells_per_module_per_block)
        is_in_neighborhood_per_other_block_per_base_block =
            plain_array(stored_is_in_neighborhood_per_other_block_per_base_block)
        total_UMIs_per_cell = plain_array(stored_total_UMIs_per_cell)
        # The cell UMIs are read one column at a time, in storage order, so all of them are never held.
        UMIs_per_gene_per_cell = canonical_array(stored_UMIs_per_gene_per_cell.array)
        require_sparse_matrix(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)
        scoring = FoundModulesScoring(;
            is_found_per_module_per_block,
            module_index_per_gene_per_block,
            mean_linear_fraction_in_environment_cells_per_module_per_block,
            std_linear_fraction_in_environment_cells_per_module_per_block,
            std_fraction_regularization_per_block,
        )

        block_index_per_cell = block_indices_of_cells(block_index_per_metacell, metacell_index_per_cell)
        cell_indices_per_block = collect_group_members(block_index_per_cell; n_groups = n_blocks)
        n_cells_per_block = length.(cell_indices_per_block)
        n_region_cells_per_block = vec(transpose(is_in_neighborhood_per_other_block_per_base_block) * n_cells_per_block)
        max_n_block_modules = maximum(n_modules_per_block)
        n_metacells_per_block = zeros(Int, n_blocks)
        for block_index in block_index_per_metacell
            n_metacells_per_block[block_index] += 1
        end
        max_n_region_metacells =
            maximum(vec(transpose(is_in_neighborhood_per_other_block_per_base_block) * n_metacells_per_block))

        n_workers = max_worker_id(n_blocks)
        mean_cells_z_score_per_max_module_per_max_region_metacell_per_worker =
            Matrix{Float32}[Matrix{Float32}(undef, max_n_block_modules, max_n_region_metacells) for _ in 1:n_workers]
        metacell_index_per_max_region_metacell_per_worker =
            Vector{Int}[Vector{Int}(undef, max_n_region_metacells) for _ in 1:n_workers]
        mean_cells_z_score_per_metacell_per_module_per_block = Vector{AbstractMatrix{Float32}}(undef, n_blocks)

        # The blocks are done in batches, whose region cells, their z-scores, and their places in the z-scores fit the
        # memory of a sweep.
        bytes_per_block = bytes_per_neighborhood_block(scoring.found_modules, n_region_cells_per_block)
        for batch_block_indices in items_per_batch_by_bytes(bytes_per_block)
            indices_of_region_cells_per_batch_block, z_score_per_found_module_per_region_cell_per_batch_block =
                compute_z_score_per_found_module_per_neighborhood_cell_per_batch_block(;
                    batch_block_indices,
                    block_index_per_cell,
                    block_cell_indices_per_block = cell_indices_per_block,
                    is_in_neighborhood_per_other_block_per_block = is_in_neighborhood_per_other_block_per_base_block,
                    UMIs_per_gene_per_cell,
                    total_UMIs_per_cell,
                    scoring,
                    sort_key_per_cell = metacell_index_per_cell,
                )

            # The batch's results are bound here, so the loop's closure captures them unboxed.
            let indices_of_region_cells_per_batch_block = indices_of_region_cells_per_batch_block,
                z_score_per_found_module_per_region_cell_per_batch_block =
                    z_score_per_found_module_per_region_cell_per_batch_block

                parallel_loop_wo_rng(
                    batch_block_indices;
                    weights = view(n_region_cells_per_block, batch_block_indices),
                    progress = DebugProgress(
                        sum(view(n_region_cells_per_block, batch_block_indices));
                        group = :mcs_loops,
                        desc = "mean_cells_z_score_per_block_per_module_per_metacell",
                    ),
                ) do block_index
                    batch_position = block_index - first(batch_block_indices) + 1
                    worker_id = current_worker_id(batch_position, length(batch_block_indices))
                    # The region's cells are ordered by their metacell, so the cells of each metacell are a contiguous
                    # range of columns below.
                    indices_of_region_cells = indices_of_region_cells_per_batch_block[batch_position]
                    n_region_cells = length(indices_of_region_cells)
                    @assert n_region_cells == n_region_cells_per_block[block_index]
                    z_score_per_found_module_per_region_cell =
                        z_score_per_found_module_per_region_cell_per_batch_block[batch_position]
                    indices_of_found_modules = scoring.found_modules.found_module_indices_per_block[block_index]
                    n_block_modules = length(indices_of_found_modules)
                    @assert n_block_modules == n_modules_per_block[block_index]

                    # The region's metacells are visited in index order, each with the contiguous range of its cells.
                    mean_cells_z_score_per_found_module_per_region_metacell =
                        mean_cells_z_score_per_max_module_per_max_region_metacell_per_worker[worker_id]
                    metacell_index_per_region_metacell = metacell_index_per_max_region_metacell_per_worker[worker_id]
                    metacell_index_per_region_cell = metacell_index_per_cell[indices_of_region_cells]
                    n_region_metacells = 0
                    first_position = 1
                    while first_position <= n_region_cells
                        metacell_index = metacell_index_per_region_cell[first_position]
                        last_position = first_position
                        while last_position < n_region_cells &&
                              metacell_index_per_region_cell[last_position + 1] == metacell_index
                            last_position += 1
                        end
                        n_region_metacells += 1
                        metacell_index_per_region_metacell[n_region_metacells] = metacell_index

                        n_metacell_cells = last_position - first_position + 1
                        @views mean_cells_z_score_per_found_module =
                            mean_cells_z_score_per_found_module_per_region_metacell[
                                1:n_block_modules,
                                n_region_metacells,
                            ]
                        @checked_turbo for found_module_position in 1:n_block_modules
                            sum_of_z_scores = 0.0
                            for position in first_position:last_position
                                sum_of_z_scores +=
                                    Float64(z_score_per_found_module_per_region_cell[found_module_position, position])
                            end
                            mean_cells_z_score_per_found_module[found_module_position] =
                                Float32(sum_of_z_scores / n_metacell_cells)
                        end

                        first_position = last_position + 1
                    end

                    mean_cells_z_score_per_metacell_per_module_per_block[block_index] = bestify(
                        sparse_mean_cells_z_score_per_metacell_per_module(;
                            mean_cells_z_score_per_found_module_per_region_metacell = view(
                                mean_cells_z_score_per_found_module_per_region_metacell,
                                1:n_block_modules,
                                1:n_region_metacells,
                            ),
                            metacell_index_per_region_metacell = view(
                                metacell_index_per_region_metacell,
                                1:n_region_metacells,
                            ),
                            module_index_per_found_module = indices_of_found_modules,
                            n_metacells,
                            n_modules,
                        ),
                    )
                    return nothing
                end
            end
        end

        # Writing into a packed repository runs a parallel loop of its own, so the matrices are written after the loop.
        # Only the (metacell, module) layout is written, which is the one the projection reads.
        for (block_name, mean_cells_z_score_per_metacell_per_module) in
            zip(name_per_block, mean_cells_z_score_per_metacell_per_module_per_block)
            set_matrix!(
                daf,
                "metacell",
                "module",
                "$(block_name)_mean_cells_z_score",
                mean_cells_z_score_per_metacell_per_module;
                relayout = false,
                overwrite,
            )
        end
    end

    return nothing
end

# The sparse (metacell, module) mean cells z-scores of a block, given those of its found modules in its region's
# metacells (in increasing index order). The other entries are zero. The matrix has the index type `bestify` would
# choose for it.
function sparse_mean_cells_z_score_per_metacell_per_module(;
    mean_cells_z_score_per_found_module_per_region_metacell::AbstractMatrix{Float32},
    metacell_index_per_region_metacell::AbstractVector{<:Integer},
    module_index_per_found_module::AbstractVector{<:Integer},
    n_metacells::Integer,
    n_modules::Integer,
)::SparseMatrixCSC{Float32}
    n_stored = count(!iszero, mean_cells_z_score_per_found_module_per_region_metacell)
    return fill_sparse_mean_cells_z_score_per_metacell_per_module(
        indtype_for_size(max(n_metacells, n_stored));
        mean_cells_z_score_per_found_module_per_region_metacell,
        metacell_index_per_region_metacell,
        module_index_per_found_module,
        n_metacells,
        n_modules,
        n_stored,
    )
end

function fill_sparse_mean_cells_z_score_per_metacell_per_module(
    ::Type{I};
    mean_cells_z_score_per_found_module_per_region_metacell::AbstractMatrix{Float32},
    metacell_index_per_region_metacell::AbstractVector{<:Integer},
    module_index_per_found_module::AbstractVector{<:Integer},
    n_metacells::Integer,
    n_modules::Integer,
    n_stored::Integer,
)::SparseMatrixCSC{Float32, I} where {I <: Integer}
    n_found_modules, n_region_metacells = size(mean_cells_z_score_per_found_module_per_region_metacell)
    colptr = Vector{I}(undef, n_modules + 1)
    rowval = Vector{I}(undef, n_stored)
    nzval = Vector{Float32}(undef, n_stored)
    colptr[1] = 1
    n_filled = 0
    found_module_position = 1
    @inbounds for module_index in 1:n_modules
        if found_module_position <= n_found_modules &&
           module_index_per_found_module[found_module_position] == module_index
            @views mean_cells_z_score_per_region_metacell =
                mean_cells_z_score_per_found_module_per_region_metacell[found_module_position, :]
            for region_metacell_position in 1:n_region_metacells
                mean_cells_z_score = mean_cells_z_score_per_region_metacell[region_metacell_position]
                if mean_cells_z_score != 0
                    n_filled += 1
                    rowval[n_filled] = metacell_index_per_region_metacell[region_metacell_position]
                    nzval[n_filled] = mean_cells_z_score
                end
            end
            found_module_position += 1
        end
        colptr[module_index + 1] = n_filled + 1
    end
    @assert n_filled == n_stored
    @assert found_module_position == n_found_modules + 1
    return SparseMatrixCSC(n_metacells, n_modules, colptr, rowval, nzval)
end

"""
    compute_stats_of_linear_fraction_in_neighborhood_cells_per_module_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_mean_linear_fraction_in_neighborhood_cells_per_module_per_block`](@ref) and
and set [`matrix_of_std_linear_fraction_in_neighborhood_cells_per_module_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [
        block_axis(RequiredInput),
        metacell_axis(RequiredInput),
        cell_axis(RequiredInput),
        module_axis(RequiredInput),
        gene_axis(RequiredInput),
    ],
    data = [
        vector_of_total_UMIs_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        matrix_of_module_per_gene_per_block(RequiredInput),
        matrix_of_is_found_per_module_per_block(RequiredInput),
        matrix_of_mean_linear_fraction_in_neighborhood_cells_per_module_per_block(CreatedOutput),
        matrix_of_std_linear_fraction_in_neighborhood_cells_per_module_per_block(CreatedOutput),
    ],
) function compute_stats_of_linear_fraction_in_neighborhood_cells_per_module_per_block!(  # NOT COMPILED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    stored_is_in_neighborhood_per_other_block_per_base_block = get_matrix(daf, "block", "block", "is_in_neighborhood")
    stored_block_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : block : index")

    @barrier daf::DafWriter begin
        mean_linear_fraction_per_module_per_block, std_linear_fraction_per_module_per_block =
            compute_stats_of_linear_fraction_in_region_cells_per_module_per_block(
                daf;
                group_index_per_cell = stored_block_index_per_cell.array,
                is_in_region_per_group_per_block = plain_array(
                    stored_is_in_neighborhood_per_other_block_per_base_block,
                ),
                loop_name = "stats_of_linear_fraction_in_neighborhood_cells_per_module_per_block",
            )

        set_matrix!(
            daf,
            "module",
            "block",
            "mean_linear_fraction_in_neighborhood_cells",
            bestify(mean_linear_fraction_per_module_per_block);
            overwrite,
        )
        set_matrix!(
            daf,
            "module",
            "block",
            "std_linear_fraction_in_neighborhood_cells",
            bestify(std_linear_fraction_per_module_per_block);
            overwrite,
        )
    end

    return nothing
end

"""
    compute_stats_of_linear_fraction_in_environment_cells_per_module_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_mean_linear_fraction_in_environment_cells_per_module_per_block`](@ref) and
and set [`matrix_of_std_linear_fraction_in_environment_cells_per_module_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [
        block_axis(RequiredInput),
        metacell_axis(RequiredInput),
        cell_axis(RequiredInput),
        module_axis(RequiredInput),
        gene_axis(RequiredInput),
    ],
    data = [
        vector_of_total_UMIs_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        matrix_of_is_in_environment_per_metacell_per_block(RequiredInput),
        matrix_of_module_per_gene_per_block(RequiredInput),
        matrix_of_is_found_per_module_per_block(RequiredInput),
        matrix_of_mean_linear_fraction_in_environment_cells_per_module_per_block(CreatedOutput),
        matrix_of_std_linear_fraction_in_environment_cells_per_module_per_block(CreatedOutput),
    ],
) function compute_stats_of_linear_fraction_in_environment_cells_per_module_per_block!(
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    stored_is_in_environment_per_metacell_per_block = get_matrix(daf, "metacell", "block", "is_in_environment")
    stored_metacell_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : index")

    @barrier daf::DafWriter begin
        mean_linear_fraction_per_module_per_block, std_linear_fraction_per_module_per_block =
            compute_stats_of_linear_fraction_in_region_cells_per_module_per_block(
                daf;
                group_index_per_cell = stored_metacell_index_per_cell.array,
                is_in_region_per_group_per_block = plain_array(stored_is_in_environment_per_metacell_per_block),
                loop_name = "stats_of_linear_fraction_in_environment_cells_per_module_per_block",
            )

        set_matrix!(
            daf,
            "module",
            "block",
            "mean_linear_fraction_in_environment_cells",
            bestify(mean_linear_fraction_per_module_per_block);
            overwrite,
        )
        set_matrix!(
            daf,
            "module",
            "block",
            "std_linear_fraction_in_environment_cells",
            bestify(std_linear_fraction_per_module_per_block);
            overwrite,
        )
    end

    return nothing
end

# Compute the mean and standard deviation of the linear fraction of each module of each block in the cells of a region
# of the block. The region of a block is the cells of the groups (e.g. blocks or metacells) that are
# `is_in_region_per_group_per_block`. The `group_index_per_cell` is zero for a cell in no group. Both are zero for a
# module that has no genes in the block. The cells are read once, in their order.
Base.@nospecializeinfer function compute_stats_of_linear_fraction_in_region_cells_per_module_per_block(
    @nospecialize(daf::DafReader);
    group_index_per_cell::AbstractVector{<:Integer},
    is_in_region_per_group_per_block::AbstractMatrix{Bool},
    loop_name::AbstractString,
)::Tuple{Matrix{Float32}, Matrix{Float32}}
    n_blocks = axis_length(daf, "block")
    n_modules = axis_length(daf, "module")
    n_genes = axis_length(daf, "gene")
    n_groups = size(is_in_region_per_group_per_block, 1)

    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    stored_total_UMIs_per_cell = get_vector(daf, "cell", "total_UMIs")
    stored_module_index_per_gene_per_block = get_query(daf, "@ gene @ block :: module ?? 0 : index")
    stored_is_found_per_module_per_block = get_matrix(daf, "module", "block", "is_found")

    mean_linear_fraction_per_module_per_block = Matrix{Float32}(undef, n_modules, n_blocks)
    std_linear_fraction_per_module_per_block = Matrix{Float32}(undef, n_modules, n_blocks)

    @barrier begin
        UMIs_per_gene_per_cell = stored_UMIs_per_gene_per_cell.array
        require_sparse_matrix(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)
        total_UMIs_per_cell = plain_array(densify(stored_total_UMIs_per_cell))
        module_index_per_gene_per_block = stored_module_index_per_gene_per_block.array

        # A module is found in a block exactly when some of its genes are in the block.
        is_found_per_module_per_block = plain_array(stored_is_found_per_module_per_block)
        max_n_block_modules = maximum(sum(is_found_per_module_per_block; dims = 1); init = 0)
        @assert max_n_block_modules <= typemax(UInt8)

        # Number the modules of each block in the order of their first gene.
        module_position_per_gene_per_block = Matrix{UInt8}(undef, n_genes, n_blocks)
        module_position_per_module_per_block = zeros(UInt8, n_modules, n_blocks)
        n_modules_per_block = Vector{Int}(undef, n_blocks)
        parallel_loop_wo_rng(1:n_blocks; name = "$(loop_name).module_positions") do block_index
            n_block_modules = 0
            for gene_index in 1:n_genes
                module_index = module_index_per_gene_per_block[gene_index, block_index]
                if module_index == 0
                    module_position_per_gene_per_block[gene_index, block_index] = 0
                else
                    if module_position_per_module_per_block[module_index, block_index] == 0
                        n_block_modules += 1
                        module_position_per_module_per_block[module_index, block_index] = n_block_modules
                    end
                    module_position_per_gene_per_block[gene_index, block_index] =
                        module_position_per_module_per_block[module_index, block_index]
                end
            end
            n_modules_per_block[block_index] = n_block_modules
            return nothing
        end

        # The blocks whose region holds each group, in ascending order.
        n_cells_per_group = zeros(Int, n_groups)
        for group_index in group_index_per_cell
            if group_index > 0
                n_cells_per_group[group_index] += 1
            end
        end
        n_region_blocks_per_group = vec(sum(is_in_region_per_group_per_block; dims = 2))
        first_region_block_position_per_group = cumsum(vcat(1, n_region_blocks_per_group))
        region_block_index_per_position = Vector{Int}(undef, first_region_block_position_per_group[end] - 1)
        next_region_block_position_per_group = first_region_block_position_per_group[1:n_groups]
        for block_index in 1:n_blocks
            for group_index in 1:n_groups
                if is_in_region_per_group_per_block[group_index, block_index]
                    region_block_index_per_position[next_region_block_position_per_group[group_index]] = block_index
                    next_region_block_position_per_group[group_index] += 1
                end
            end
        end
        n_region_cells_per_block = Vector{Int}(vec(transpose(is_in_region_per_group_per_block) * n_cells_per_group))

        # Sum each block module's linear fraction, and its square, over the region cells, a cell at a time.
        indices_of_grouped_cells = findall(group_index -> group_index > 0, group_index_per_cell)
        sum_fractions_per_block_module_per_block, sum_squared_fractions_per_block_module_per_block, _ =
            parallel_reduce_columns(
                (state, other_state, positions) -> merged_module_fraction_sums!(state, other_state, positions),
                UMIs_per_gene_per_cell;
                new_state = () -> (
                    zeros(Float64, max_n_block_modules, n_blocks),
                    zeros(Float64, max_n_block_modules, n_blocks),
                    Vector{UInt32}(undef, max_n_block_modules),
                ),
                reset_state = state -> (fill!(state[1], 0.0), fill!(state[2], 0.0), state[3]),
                state_length = max_n_block_modules * n_blocks,
                columns = indices_of_grouped_cells,
                name = loop_name,
                progress = DebugProgress(length(indices_of_grouped_cells); group = :mcs_loops, desc = loop_name),
            ) do state, cell_index, column
                leaf_sum_fractions_per_block_module_per_block,
                leaf_sum_squared_fractions_per_block_module_per_block,
                module_UMIs_per_max_block_module = state
                group_index = group_index_per_cell[cell_index]
                cell_total_UMIs = total_UMIs_per_cell[cell_index]
                first_region_block_position = first_region_block_position_per_group[group_index]
                last_region_block_position = first_region_block_position_per_group[group_index + 1] - 1
                @inbounds for region_block_position in first_region_block_position:last_region_block_position
                    block_index = region_block_index_per_position[region_block_position]
                    n_block_modules = n_modules_per_block[block_index]
                    if n_block_modules > 0
                        module_UMIs_per_block_module = view(module_UMIs_per_max_block_module, 1:n_block_modules)
                        sum_cell_UMIs_per_position!(
                            module_UMIs_per_block_module,
                            column,
                            view(module_position_per_gene_per_block, :, block_index),
                        )
                        for module_position in 1:n_block_modules
                            fraction = module_UMIs_per_block_module[module_position] / cell_total_UMIs
                            leaf_sum_fractions_per_block_module_per_block[module_position, block_index] += fraction
                            leaf_sum_squared_fractions_per_block_module_per_block[module_position, block_index] +=
                                fraction * fraction
                        end
                    end
                end
                return state
            end

        for block_index in 1:n_blocks
            n_region_cells = n_region_cells_per_block[block_index]
            @assert n_region_cells > 0
            for module_index in 1:n_modules
                module_position = module_position_per_module_per_block[module_index, block_index]
                if module_position == 0
                    mean_linear_fraction_per_module_per_block[module_index, block_index] = 0.0f0  # UNTESTED
                    std_linear_fraction_per_module_per_block[module_index, block_index] = 0.0f0  # UNTESTED
                    continue  # UNTESTED
                end
                sum_fractions = sum_fractions_per_block_module_per_block[module_position, block_index]
                sum_squared_fractions = sum_squared_fractions_per_block_module_per_block[module_position, block_index]
                mean_fraction = sum_fractions / n_region_cells
                mean_linear_fraction_per_module_per_block[module_index, block_index] = Float32(mean_fraction)
                if n_region_cells > 1
                    variance = max((sum_squared_fractions - sum_fractions * mean_fraction) / (n_region_cells - 1), 0.0)
                    std_linear_fraction_per_module_per_block[module_index, block_index] = Float32(sqrt(variance))
                else
                    std_linear_fraction_per_module_per_block[module_index, block_index] = 0.0f0  # UNTESTED
                end
            end
        end
    end

    return (mean_linear_fraction_per_module_per_block, std_linear_fraction_per_module_per_block)
end

# Merge the `positions` of the module fraction sums of the `other_state` into the `state` of the reduction of
# `compute_stats_of_linear_fraction_in_region_cells_per_module_per_block`.
function merged_module_fraction_sums!(state::Tuple, other_state::Tuple, positions::AbstractUnitRange{<:Integer})::Tuple
    view(state[1], positions) .+= view(other_state[1], positions)
    view(state[2], positions) .+= view(other_state[2], positions)
    return state
end

"""
    compute_stats_of_euclidean_modules_cells_distance_per_metacell!(
        daf::DafWriter;
        std_UMIs_regularization::AbstractFloat = $(DEFAULT.std_UMIs_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_mean_euclidean_modules_cells_distance_per_metacell`](@ref),
[`vector_of_std_euclidean_modules_cells_distance_per_metacell`](@ref) and
[`vector_of_metacell_modules_z_score_per_cell`](@ref). The distance between a cell and its metacell is measured in the
space sharpening clusters cells in. That is, it is the Euclidean distance between the cell's z-scores of the found
modules of the metacell's block and the metacell's
[`tensor_of_mean_cells_z_score_per_block_per_module_per_metacell`](@ref). The z-scores are computed as in
[`compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!`](@ref), using the same
`std_UMIs_regularization`. The mean and the standard deviation are of the distances of the metacell's cells.
[`compute_cells_projection!`](@ref Metacells.ProjectCells.compute_cells_projection!) uses them to compute the z score
of a query cell relative to its projected metacell.

The z score of each cell is punctuated, as in the outlier detection of
[`sharpen_metacells!`](@ref Metacells.SharpenMetacells.sharpen_metacells!). It is the cell's distance from the center of
the metacell's other cells, compared with the mean and standard deviation of the other cells' distances from that same
center. It is zero in a metacell of fewer than 4 cells, and infinite for a cell with no metacell.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [
        block_axis(RequiredInput),
        metacell_axis(RequiredInput),
        cell_axis(RequiredInput),
        gene_axis(RequiredInput),
        module_axis(RequiredInput),
    ],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_module_per_gene_per_block(RequiredInput),
        matrix_of_is_found_per_module_per_block(RequiredInput),
        vector_of_n_modules_per_block(RequiredInput),
        matrix_of_mean_linear_fraction_in_environment_cells_per_module_per_block(RequiredInput),
        matrix_of_std_linear_fraction_in_environment_cells_per_module_per_block(RequiredInput),
        vector_of_total_neighborhood_UMIs_per_block(RequiredInput),
        vector_of_n_neighborhood_cells_per_block(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        vector_of_mean_euclidean_modules_cells_distance_per_metacell(CreatedOutput),
        vector_of_std_euclidean_modules_cells_distance_per_metacell(CreatedOutput),
        vector_of_metacell_modules_z_score_per_cell(CreatedOutput),
    ],
) function compute_stats_of_euclidean_modules_cells_distance_per_metacell!(
    daf::DafWriter;
    std_UMIs_regularization::AbstractFloat = function_default(
        compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!,
        :std_UMIs_regularization,
    ),
    overwrite::Bool = false,
)::Nothing
    @assert std_UMIs_regularization > 0
    n_cells = axis_length(daf, "cell")
    n_metacells = axis_length(daf, "metacell")
    n_blocks = axis_length(daf, "block")

    stored_block_index_per_metacell = get_query(daf, "@ metacell : block : index")
    stored_metacell_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : index")
    stored_module_index_per_gene_per_block = get_query(daf, "@ gene @ block :: module ?? 0 : index")
    stored_is_found_per_module_per_block = get_matrix(daf, "module", "block", "is_found")
    stored_n_modules_per_block = get_vector(daf, "block", "n_modules")
    stored_mean_linear_fraction_in_environment_cells_per_module_per_block =
        get_matrix(daf, "module", "block", "mean_linear_fraction_in_environment_cells")
    stored_std_linear_fraction_in_environment_cells_per_module_per_block =
        get_matrix(daf, "module", "block", "std_linear_fraction_in_environment_cells")
    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    stored_total_UMIs_per_cell = get_vector(daf, "cell", "total_UMIs")
    std_fraction_regularization_per_block = compute_std_fraction_regularization_per_block(daf; std_UMIs_regularization)

    @barrier daf::DafWriter begin
        block_index_per_metacell = stored_block_index_per_metacell.array
        metacell_index_per_cell = stored_metacell_index_per_cell.array
        module_index_per_gene_per_block = stored_module_index_per_gene_per_block.array
        is_found_per_module_per_block = plain_array(stored_is_found_per_module_per_block)
        n_modules_per_block = plain_array(stored_n_modules_per_block)
        mean_linear_fraction_in_environment_cells_per_module_per_block =
            plain_array(stored_mean_linear_fraction_in_environment_cells_per_module_per_block)
        std_linear_fraction_in_environment_cells_per_module_per_block =
            plain_array(stored_std_linear_fraction_in_environment_cells_per_module_per_block)
        total_UMIs_per_cell = plain_array(stored_total_UMIs_per_cell)
        # The cell UMIs are read one column at a time, in storage order, so all of them are never held.
        UMIs_per_gene_per_cell = canonical_array(stored_UMIs_per_gene_per_cell.array)
        require_sparse_matrix(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)
        scoring = FoundModulesScoring(;
            is_found_per_module_per_block,
            module_index_per_gene_per_block,
            mean_linear_fraction_in_environment_cells_per_module_per_block,
            std_linear_fraction_in_environment_cells_per_module_per_block,
            std_fraction_regularization_per_block,
        )

        block_index_per_cell = block_indices_of_cells(block_index_per_metacell, metacell_index_per_cell)
        cell_indices_per_block = collect_group_members(block_index_per_cell; n_groups = n_blocks)
        n_cells_per_block = length.(cell_indices_per_block)
        max_n_block_cells = maximum(n_cells_per_block)
        max_n_block_modules = maximum(n_modules_per_block)
        n_cells_per_metacell = zeros(Int, n_metacells)
        for metacell_index in metacell_index_per_cell
            if metacell_index > 0
                n_cells_per_metacell[metacell_index] += 1
            end
        end
        max_n_metacell_cells = maximum(n_cells_per_metacell)

        mean_distance_per_metacell = zeros(Float32, n_metacells)
        std_distance_per_metacell = zeros(Float32, n_metacells)
        # A cell with no metacell keeps the `Inf` (approved, and documented in the contract).
        z_score_per_cell = fill(Inf32, n_cells)

        z_score_per_found_module_per_block_cell_per_block = compute_z_score_per_found_module_per_block_cell_per_block(;
            scoring,
            block_index_per_cell,
            block_cell_indices_per_block = cell_indices_per_block,
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell,
        )

        n_workers = max_worker_id(n_blocks)
        metacell_order_per_max_block_cell_per_worker =
            Vector{Int}[Vector{Int}(undef, max_n_block_cells) for _ in 1:n_workers]
        punctuated_distance_buffers_per_worker = PunctuatedDistanceBuffers[
            PunctuatedDistanceBuffers(; max_n_dims = max_n_block_modules, max_n_points = max_n_metacell_cells) for
            _ in 1:n_workers
        ]

        parallel_loop_wo_rng(
            1:n_blocks;
            weights = n_cells_per_block,
            progress = DebugProgress(
                sum(n_cells_per_block);
                group = :mcs_loops,
                desc = "stats_of_euclidean_modules_cells_distance_per_metacell",
            ),
        ) do block_index
            worker_id = current_worker_id(block_index, n_blocks)
            indices_of_block_cells = cell_indices_per_block[block_index]
            n_block_cells = length(indices_of_block_cells)
            if n_block_cells == 0
                return nothing  # UNTESTED
            end

            # The block's cells in the order of their metacell, so the cells of each metacell are a contiguous range of
            # it. These are the columns of the block's z-scores.
            @views metacell_order_per_block_cell =
                metacell_order_per_max_block_cell_per_worker[worker_id][1:n_block_cells]
            sortperm!(metacell_order_per_block_cell, view(metacell_index_per_cell, indices_of_block_cells))
            z_score_per_found_module_per_block_cell = z_score_per_found_module_per_block_cell_per_block[block_index]
            @assert size(z_score_per_found_module_per_block_cell, 1) == n_modules_per_block[block_index]

            # The center of a metacell's cells is its mean cells z-score in the block (see
            # `compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!`), so the distances are from it.
            punctuated_distance_buffers = punctuated_distance_buffers_per_worker[worker_id]
            first_position = 1
            while first_position <= n_block_cells
                metacell_index =
                    metacell_index_per_cell[indices_of_block_cells[metacell_order_per_block_cell[first_position]]]
                last_position = first_position
                while last_position < n_block_cells &&
                      metacell_index_per_cell[indices_of_block_cells[metacell_order_per_block_cell[last_position + 1]]] ==
                      metacell_index
                    last_position += 1
                end

                @views block_cell_positions = metacell_order_per_block_cell[first_position:last_position]
                squared_distance_per_metacell_cell = compute_punctuated_distance_z_score_per_point!(
                    view(z_score_per_cell, view(indices_of_block_cells, block_cell_positions)),
                    z_score_per_found_module_per_block_cell,
                    block_cell_positions;
                    buffers = punctuated_distance_buffers,
                )

                n_metacell_cells = last_position - first_position + 1
                @assert n_metacell_cells > 1
                sum_distances = 0.0
                sum_squared_distances = 0.0
                @checked_turbo for metacell_cell_position in 1:n_metacell_cells
                    squared_distance = squared_distance_per_metacell_cell[metacell_cell_position]
                    sum_distances += sqrt(squared_distance)
                    sum_squared_distances += squared_distance
                end
                mean_distance = sum_distances / n_metacell_cells
                mean_distance_per_metacell[metacell_index] = mean_distance
                std_distance_per_metacell[metacell_index] = sqrt(
                    floored_distance_variance(
                        (sum_squared_distances - sum_distances * mean_distance) / (n_metacell_cells - 1),
                        maximum(squared_distance_per_metacell_cell),
                    ),
                )

                first_position = last_position + 1
            end

            return nothing
        end

        set_vector!(
            daf,
            "metacell",
            "mean_euclidean_modules_cells_distance",
            bestify(mean_distance_per_metacell);
            overwrite,
        )
        set_vector!(
            daf,
            "metacell",
            "std_euclidean_modules_cells_distance",
            bestify(std_distance_per_metacell);
            overwrite,
        )
        set_vector!(daf, "cell", "metacell_modules_z_score", z_score_per_cell; overwrite)
    end
    return nothing
end

# Compute and return the maximum (across the block's found modules) cells_dispersion - the ratio between the actual
# standard deviation of normalized module UMIs in the given group of cells (e.g. a metacell or a candidate cluster)
# and the standard deviation expected from pure multinomial sampling noise. Also fills the per-module values into the
# `cells_dispersion_per_module` scratch (zero for non-found modules and for modules that don't pass the effective
# threshold). If no found module's mean reaches `min_module_UMIs`, the threshold is auto-reduced by integer steps until
# at least one module qualifies (concretely: `effective_threshold = min(min_module_UMIs, floor(max_mean))`). Returns 0
# when there are fewer than two cells, no found modules, or every found module has mean = 0. The module UMIs of the
# cells are read from the `module_UMIs_per_found_module_per_region_cell`, at the `region_positions_of_cells`.
function maximal_cells_dispersion_of_modules!(;
    cells_dispersion_per_module::AbstractVector{<:AbstractFloat},
    mean_normalized_per_module::AbstractVector{<:AbstractFloat},
    indices_of_cells::AbstractVector{<:Integer},
    module_UMIs_per_found_module_per_region_cell::AbstractMatrix{UInt32},
    region_positions_of_cells::AbstractVector{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    is_found_per_module::Union{AbstractVector{Bool}, BitVector},
    total_UMIs_per_max_cells::AbstractVector{<:AbstractFloat},
    normalized_factor_per_max_cells::AbstractVector{<:AbstractFloat},
    normalized_UMIs_quantile::AbstractFloat,
    min_module_UMIs::Integer,
)::AbstractFloat
    @assert any(is_found_per_module)
    cells_dispersion_per_module .= 0
    mean_normalized_per_module .= 0
    n_cells = length(indices_of_cells)
    if n_cells < 2
        return 0.0f0  # UNTESTED
    end

    @views total_UMIs_per_cells = total_UMIs_per_max_cells[1:n_cells]
    @views normalized_factor_per_cells = normalized_factor_per_max_cells[1:n_cells]

    normalized_factor_per_cells .= getindex.(Ref(total_UMIs_per_cell), indices_of_cells)
    total_UMIs_per_cells .= normalized_factor_per_cells
    normalized_total_UMIs = quantile!(total_UMIs_per_cells, normalized_UMIs_quantile)
    @. normalized_factor_per_cells = normalized_total_UMIs / normalized_factor_per_cells

    # Single pass: per found module with a positive mean, compute mean + dispersion in the same per-cell loop. Store
    # both in scratch. Track max mean so the effective threshold can be derived from the data after the loop instead of
    # iterating thresholds.
    n_modules = length(is_found_per_module)
    max_mean_normalized_module_UMIs = 0.0
    found_module_position = 0
    for module_index in 1:n_modules
        if !is_found_per_module[module_index]
            continue
        end
        found_module_position += 1

        sum_normalized_module_UMIs = 0.0
        sum_squared_normalized_module_UMIs = 0.0
        for cell_position in 1:n_cells
            module_UMIs = module_UMIs_per_found_module_per_region_cell[
                found_module_position,
                region_positions_of_cells[cell_position],
            ]
            normalized_module_UMIs = module_UMIs * Float64(normalized_factor_per_cells[cell_position])
            sum_normalized_module_UMIs += normalized_module_UMIs
            sum_squared_normalized_module_UMIs += normalized_module_UMIs * normalized_module_UMIs
        end

        mean_normalized_module_UMIs = sum_normalized_module_UMIs / n_cells
        if mean_normalized_module_UMIs <= 0
            continue  # UNTESTED
        end
        mean_normalized_per_module[module_index] = mean_normalized_module_UMIs

        actual_var_normalized_module_UMIs = max(
            (sum_squared_normalized_module_UMIs - sum_normalized_module_UMIs * mean_normalized_module_UMIs) /
            (n_cells - 1),
            0.0,
        )
        cells_dispersion_per_module[module_index] =
            Float32(sqrt(actual_var_normalized_module_UMIs / mean_normalized_module_UMIs))
        max_mean_normalized_module_UMIs = max(max_mean_normalized_module_UMIs, mean_normalized_module_UMIs)
    end

    if max_mean_normalized_module_UMIs <= 0
        return 0.0f0  # UNTESTED
    end

    effective_threshold = min(Float64(min_module_UMIs), floor(max_mean_normalized_module_UMIs))

    max_cells_dispersion = 0.0f0
    for module_index in 1:n_modules
        if !is_found_per_module[module_index]
            continue
        end
        if mean_normalized_per_module[module_index] < effective_threshold
            cells_dispersion_per_module[module_index] = 0
        else
            max_cells_dispersion = max(max_cells_dispersion, cells_dispersion_per_module[module_index])
        end
    end

    return max_cells_dispersion
end

"""
    compute_matrix_of_cells_dispersion_per_metacell_per_module!(
        daf::DafWriter;
        normalized_UMIs_quantile::AbstractFloat = $(DEFAULT.normalized_UMIs_quantile),
        min_module_UMIs::Integer = $(DEFAULT.min_module_UMIs),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_cells_dispersion_per_metacell_per_module`](@ref). For each metacell and each gene module of
the metacell's block, set the value to the ratio between the actual standard deviation of the (normalized) UMIs of the
module in the cells of the metacell, and the expected standard deviation assuming all the noise is technical multinomial
sampling noise.

We normalize each cell total UMIs to the `normalized_UMIs_quantile` of the cells in each metacell. The expected standard
deviation is the square root of the mean normalized UMIs of the module in the cells (this reflect pure multinomial
sampling noise). We set the dispersion to 0 for non-found modules, and found modules whose mean normalized UMIs in the
cells is below `min_module_UMIs`.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [
        block_axis(RequiredInput),
        metacell_axis(RequiredInput),
        cell_axis(RequiredInput),
        gene_axis(RequiredInput),
        module_axis(RequiredInput),
    ],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_n_cells_per_metacell(RequiredInput),
        matrix_of_is_found_per_module_per_block(RequiredInput),
        matrix_of_module_per_gene_per_block(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        matrix_of_cells_dispersion_per_metacell_per_module(CreatedOutput),
    ],
) function compute_matrix_of_cells_dispersion_per_metacell_per_module!(
    daf::DafWriter;
    normalized_UMIs_quantile::AbstractFloat = 0.25,
    min_module_UMIs::Integer = 9,
    overwrite::Bool = false,
)::Nothing
    @assert 0 <= normalized_UMIs_quantile <= 1
    @assert min_module_UMIs >= 0

    n_blocks = axis_length(daf, "block")
    n_metacells = axis_length(daf, "metacell")
    n_modules = axis_length(daf, "module")

    stored_block_index_per_metacell = get_query(daf, "@ metacell : block : index")
    stored_metacell_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : index")
    stored_module_index_per_gene_per_block = get_query(daf, "@ gene @ block :: module ?? 0 : index")
    stored_is_found_per_module_per_block = get_matrix(daf, "module", "block", "is_found")

    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    stored_total_UMIs_per_cell = get_vector(daf, "cell", "total_UMIs")
    stored_n_cells_per_metacell = get_vector(daf, "metacell", "n_cells")

    @barrier daf::DafWriter begin
        block_index_per_metacell = stored_block_index_per_metacell.array
        metacell_index_per_cell = stored_metacell_index_per_cell.array
        module_index_per_gene_per_block = stored_module_index_per_gene_per_block.array
        is_found_per_module_per_block = plain_array(stored_is_found_per_module_per_block)
        total_UMIs_per_cell = plain_array(densify(stored_total_UMIs_per_cell))
        n_cells_per_metacell = plain_array(stored_n_cells_per_metacell)
        max_n_metacell_cells = maximum(n_cells_per_metacell)
        # The cell UMIs are read one column at a time, in storage order, so all of them are never held.
        UMIs_per_gene_per_cell = canonical_array(stored_UMIs_per_gene_per_cell.array)
        require_sparse_matrix(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)

        max_cells_dispersion_per_per_metacell = zeros(Float32, n_metacells)
        cells_dispersion_per_module_per_metacell = zeros(Float32, n_modules, n_metacells)

        cell_indices_per_metacell = collect_group_members(metacell_index_per_cell; n_groups = n_metacells)

        # The module UMIs of each cell in the found modules of its metacell's block, in one sweep over the cells.
        block_index_per_cell = block_indices_of_cells(block_index_per_metacell, metacell_index_per_cell)
        block_position_per_cell, module_UMIs_per_found_module_per_block_cell_per_block =
            compute_module_UMIs_per_found_module_per_block_cell_per_block(;
                found_modules = FoundModules(; is_found_per_module_per_block, module_index_per_gene_per_block),
                block_index_per_cell,
                block_cell_indices_per_block = collect_group_members(block_index_per_cell; n_groups = n_blocks),
                UMIs_per_gene_per_cell,
            )

        n_workers = max_worker_id(n_metacells)
        total_UMIs_per_max_metacell_cell_per_worker =
            Vector{Float32}[Vector{Float32}(undef, max_n_metacell_cells) for _ in 1:n_workers]
        normalized_factor_per_max_metacell_cell_per_worker =
            Vector{Float32}[Vector{Float32}(undef, max_n_metacell_cells) for _ in 1:n_workers]
        mean_normalized_per_module_per_worker = Vector{Float32}[Vector{Float32}(undef, n_modules) for _ in 1:n_workers]

        parallel_loop_wo_rng(
            1:n_metacells;
            progress = DebugProgress(
                sum(n_cells_per_metacell);
                group = :mcs_loops,
                desc = "cells_dispersion_per_metacell_per_module",
            ),
            weights = n_cells_per_metacell,
        ) do metacell_index
            worker_id = current_worker_id(metacell_index, n_metacells)
            total_UMIs_per_max_metacell_cell = total_UMIs_per_max_metacell_cell_per_worker[worker_id]
            normalized_factor_per_max_metacell_cell = normalized_factor_per_max_metacell_cell_per_worker[worker_id]

            indices_of_metacell_cells = cell_indices_per_metacell[metacell_index]
            n_metacell_cells = length(indices_of_metacell_cells)
            @assert n_metacell_cells == n_cells_per_metacell[metacell_index]

            if n_metacell_cells == 1
                return nothing
            end

            block_index = block_index_per_metacell[metacell_index]

            @views is_found_per_module = is_found_per_module_per_block[:, block_index]
            @views cells_dispersion_per_module = cells_dispersion_per_module_per_metacell[:, metacell_index]

            module_UMIs_per_found_module_per_block_cell =
                module_UMIs_per_found_module_per_block_cell_per_block[block_index]
            max_cells_dispersion_per_per_metacell[metacell_index] = maximal_cells_dispersion_of_modules!(;
                cells_dispersion_per_module,
                mean_normalized_per_module = mean_normalized_per_module_per_worker[worker_id],
                indices_of_cells = indices_of_metacell_cells,
                module_UMIs_per_found_module_per_region_cell = module_UMIs_per_found_module_per_block_cell,
                region_positions_of_cells = view(block_position_per_cell, indices_of_metacell_cells),
                total_UMIs_per_cell,
                is_found_per_module,
                total_UMIs_per_max_cells = total_UMIs_per_max_metacell_cell,
                normalized_factor_per_max_cells = normalized_factor_per_max_metacell_cell,
                normalized_UMIs_quantile,
                min_module_UMIs,
            )
            return nothing
        end

        set_matrix!(
            daf,
            "module",
            "metacell",
            "cells_dispersion",
            bestify(cells_dispersion_per_module_per_metacell);
            overwrite,
        )
        @debug (
            "Mean max cells dispersion per metacell per found module: " *
            "$(mean(Float64, max_cells_dispersion_per_per_metacell))"
        ) _group = :mcs_results
    end

    return nothing
end

# The block of the metacell of each cell, and zero for the cells which have no metacell.
function block_indices_of_cells(
    block_index_per_metacell::AbstractVector{T},
    metacell_index_per_cell::AbstractVector{<:Integer},
)::Vector{T} where {T <: Integer}
    return T[
        metacell_index == 0 ? zero(T) : block_index_per_metacell[metacell_index] for
        metacell_index in metacell_index_per_cell
    ]
end

# The z-score regularization of each block. It is specified in UMIs; convert it to a linear fraction using the mean
# total UMIs of a cell in each block's neighborhood.
Base.@nospecializeinfer function compute_std_fraction_regularization_per_block(
    @nospecialize(daf::DafReader);
    std_UMIs_regularization::AbstractFloat,
)::Vector{Float32}
    stored_total_neighborhood_UMIs_per_block = get_vector(daf, "block", "total_neighborhood_UMIs")
    stored_n_neighborhood_cells_per_block = get_vector(daf, "block", "n_neighborhood_cells")
    return @barrier begin
        total_neighborhood_UMIs_per_block = plain_array(stored_total_neighborhood_UMIs_per_block)
        @assert all(>(0), total_neighborhood_UMIs_per_block)
        n_neighborhood_cells_per_block = plain_array(stored_n_neighborhood_cells_per_block)
        Float32.(std_UMIs_regularization .* n_neighborhood_cells_per_block ./ total_neighborhood_UMIs_per_block)
    end
end

# The regularized z-score of a cell's module UMIs, against the module's linear fraction in the environment cells. The
# arithmetic is in `Float64`. The types are `Real` because `@turbo` calls this with SIMD vectors.
@inline function regularized_module_z_score(  # UNTESTED
    module_UMIs::Real,
    total_UMIs::Real,
    mean_linear_fraction::Real,
    std_linear_fraction::Real,
    std_fraction_regularization::Real,
)::Real
    delta_fraction = Float64(module_UMIs) / total_UMIs - Float64(mean_linear_fraction)
    return (delta_fraction + copysign(Float64(std_fraction_regularization), delta_fraction)) /
           (Float64(std_linear_fraction) + Float64(std_fraction_regularization))
end

# The found modules of each block (in ascending order), the position of each gene's module among its block's found
# modules (0 if the gene is in no module, or its module isn't found in the block), and the module of each gene in each
# block. This is what summing the UMIs of a cell in the found modules of a block takes. The found positions are one
# lookup per stored UMI, of the smallest unsigned type that holds them, so a sweep over cells of many blocks keeps more
# of them in cache.
struct FoundModules{P <: Unsigned, G <: AbstractMatrix{<:Integer}}
    found_module_indices_per_block::Vector{Vector{UInt32}}
    found_position_per_gene_per_block::Matrix{P}
    module_index_per_gene_per_block::G
end

function FoundModules(;
    is_found_per_module_per_block::AbstractMatrix{Bool},
    module_index_per_gene_per_block::AbstractMatrix{<:Integer},
)::FoundModules
    n_modules, n_blocks = size(is_found_per_module_per_block)
    @assert n_modules <= typemax(UInt32)
    @assert size(module_index_per_gene_per_block, 2) == n_blocks
    found_module_indices_per_block = Vector{UInt32}[
        Vector{UInt32}(findall(view(is_found_per_module_per_block, :, block_index))) for block_index in 1:n_blocks
    ]
    found_position_per_module_per_block = zeros(UInt32, size(is_found_per_module_per_block))
    for (block_index, found_module_indices) in enumerate(found_module_indices_per_block)
        found_position_per_module_per_block[found_module_indices, block_index] .= 1:length(found_module_indices)
    end

    max_n_found_modules = maximum(length, found_module_indices_per_block; init = 0)
    found_position_type = if max_n_found_modules <= typemax(UInt8)
        UInt8
    elseif max_n_found_modules <= typemax(UInt16)
        UInt16
    else
        UInt32
    end
    found_position_per_gene_per_block = zeros(found_position_type, size(module_index_per_gene_per_block))
    fill_found_position_per_gene_per_block!(
        found_position_per_gene_per_block,
        module_index_per_gene_per_block,
        found_position_per_module_per_block,
    )

    return FoundModules(
        found_module_indices_per_block,
        found_position_per_gene_per_block,
        module_index_per_gene_per_block,
    )
end

# Set the found position of each gene in each block, from the module of the gene in the block and the found position of
# the module in the block (0 for no module).
function fill_found_position_per_gene_per_block!(
    found_position_per_gene_per_block::Matrix{<:Unsigned},
    module_index_per_gene_per_block::AbstractMatrix{<:Integer},
    found_position_per_module_per_block::AbstractMatrix{<:Integer},
)::Nothing
    n_genes, n_blocks = size(found_position_per_gene_per_block)
    parallel_loop_wo_rng(1:n_blocks; name = "found_position_per_gene_per_block") do block_index
        for gene_index in 1:n_genes
            module_index = module_index_per_gene_per_block[gene_index, block_index]
            if module_index > 0
                found_position_per_gene_per_block[gene_index, block_index] =
                    found_position_per_module_per_block[module_index, block_index]
            end
        end
        return nothing
    end
    return nothing
end

# What the z-scores of a cell in the found modules of a block take: the `found_modules`, and the environment's
# statistics of each module in each block.
struct FoundModulesScoring{
    P <: Unsigned,
    G <: AbstractMatrix{<:Integer},
    M <: AbstractMatrix{<:AbstractFloat},
    S <: AbstractMatrix{<:AbstractFloat},
    R <: AbstractVector{<:AbstractFloat},
}
    found_modules::FoundModules{P, G}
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
    return FoundModulesScoring(
        FoundModules(; is_found_per_module_per_block, module_index_per_gene_per_block),
        mean_linear_fraction_in_environment_cells_per_module_per_block,
        std_linear_fraction_in_environment_cells_per_module_per_block,
        std_fraction_regularization_per_block,
    )
end

# Sum the UMIs of a cell in each found module of the `block_index`, from its stored genes and their UMIs, in the start
# of the `module_UMIs_per_max_found_module`. Return the number of the block's found modules.
@inline function sum_cell_UMIs_per_found_module!(
    module_UMIs_per_max_found_module::AbstractVector{UInt32},
    found_modules::FoundModules;
    block_index::Integer,
    gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer},
)::Int
    n_found_modules = length(found_modules.found_module_indices_per_block[block_index])
    @views module_UMIs_per_found_module = module_UMIs_per_max_found_module[1:n_found_modules]
    fill!(module_UMIs_per_found_module, 0)

    found_position_per_gene_per_block = found_modules.found_position_per_gene_per_block
    @inbounds for stored_index in eachindex(gene_index_per_stored)
        found_position = found_position_per_gene_per_block[gene_index_per_stored[stored_index], block_index]
        if found_position > 0
            module_UMIs_per_found_module[found_position] += UMIs_per_stored[stored_index]
        end
    end

    return n_found_modules
end

# Set the z-scores of a cell in the found modules of the `block_index`, from its stored genes, their UMIs, and its total
# UMIs. The cell's UMIs of each found module are summed in the start of the `module_UMIs_per_max_found_module`.
@inline function compute_cell_z_score_per_found_module!(
    z_score_per_found_module::AbstractVector{<:AbstractFloat},
    module_UMIs_per_max_found_module::AbstractVector{UInt32},
    scoring::FoundModulesScoring;
    block_index::Integer,
    gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer},
    total_UMIs::Integer,
)::Nothing
    n_found_modules = sum_cell_UMIs_per_found_module!(
        module_UMIs_per_max_found_module,
        scoring.found_modules;
        block_index,
        gene_index_per_stored,
        UMIs_per_stored,
    )
    @assert length(z_score_per_found_module) == n_found_modules

    std_fraction_regularization = scoring.std_fraction_regularization_per_block[block_index]
    @inbounds for (found_position, module_index) in
                  enumerate(scoring.found_modules.found_module_indices_per_block[block_index])
        std_linear_fraction =
            scoring.std_linear_fraction_in_environment_cells_per_module_per_block[module_index, block_index]
        @assert std_linear_fraction > 0
        z_score_per_found_module[found_position] = regularized_module_z_score(
            module_UMIs_per_max_found_module[found_position],
            total_UMIs,
            scoring.mean_linear_fraction_in_environment_cells_per_module_per_block[module_index, block_index],
            std_linear_fraction,
            std_fraction_regularization,
        )
    end

    return nothing
end

# The bytes of each block's neighborhood cells, their z-scores in the block's found modules, and their places in the
# z-scores, as `compute_z_score_per_found_module_per_neighborhood_cell_per_batch_block` takes them, given the number of
# the neighborhood cells of each block.
function bytes_per_neighborhood_block(
    found_modules::FoundModules,
    n_neighborhood_cells_per_block::AbstractVector{<:Integer},
)::Vector{Int}
    return Int[
        (4 * length(found_module_indices) + 12) * n_neighborhood_cells for
        (found_module_indices, n_neighborhood_cells) in
        zip(found_modules.found_module_indices_per_block, n_neighborhood_cells_per_block)
    ]
end

# The neighborhood cells of each of the `batch_block_indices` (in ascending order), and their z-scores of the block's
# found modules. A block's neighborhood cells are the cells of the blocks in its neighborhood. The z-scores are computed
# in one sweep over the cells in storage order. Each cell's places in the z-scores are its (batch block, column) pairs,
# in the order of the batch blocks. Given a `sort_key_per_cell`, the neighborhood cells of each block are sorted by it
# (stably), so the cells of the same key are a contiguous range of columns.
function compute_z_score_per_found_module_per_neighborhood_cell_per_batch_block(;
    batch_block_indices::AbstractUnitRange{<:Integer},
    block_index_per_cell::AbstractVector{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{UInt32}},
    is_in_neighborhood_per_other_block_per_block::Union{AbstractMatrix{Bool}, BitMatrix},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    scoring::FoundModulesScoring,
    sort_key_per_cell::Maybe{AbstractVector{<:Integer}} = nothing,
)::Tuple{Vector{Vector{UInt32}}, Vector{Matrix{Float32}}}
    @assert UMIs_per_gene_per_cell isa AbstractSparseMatrixCSC
    n_cells = length(block_index_per_cell)
    n_blocks = length(block_cell_indices_per_block)
    n_batch_blocks = length(batch_block_indices)
    @assert n_batch_blocks <= typemax(UInt32)

    # The positions of the batch blocks whose neighborhood holds each block, in ascending order.
    batch_positions_per_block = Vector{UInt32}[UInt32[] for _ in 1:n_blocks]
    for (batch_position, block_index) in enumerate(batch_block_indices)
        for other_block_index in findall(view(is_in_neighborhood_per_other_block_per_block, :, block_index))
            push!(batch_positions_per_block[other_block_index], batch_position)
        end
    end

    indices_of_neighborhood_cells_per_batch_block = Vector{Vector{UInt32}}(undef, n_batch_blocks)
    parallel_loop_wo_rng(1:n_batch_blocks; name = "neighborhood_cells_per_batch_block") do batch_position
        block_index = batch_block_indices[batch_position]
        indices_of_neighborhood_cells = members_of_groups(
            block_cell_indices_per_block,
            view(is_in_neighborhood_per_other_block_per_block, :, block_index),
        )
        if sort_key_per_cell !== nothing
            indices_of_neighborhood_cells =
                indices_of_neighborhood_cells[sortperm(sort_key_per_cell[indices_of_neighborhood_cells])]
        end
        indices_of_neighborhood_cells_per_batch_block[batch_position] = indices_of_neighborhood_cells
        return nothing
    end
    z_score_per_found_module_per_neighborhood_cell_per_batch_block = Matrix{Float32}[
        Matrix{Float32}(
            undef,
            length(scoring.found_modules.found_module_indices_per_block[block_index]),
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
    max_n_block_modules = maximum(length, scoring.found_modules.found_module_indices_per_block; init = 0)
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

# One sweep over the cells, in storage order, which sums the UMIs of each cell in the found modules of its block, and,
# given a `FoundModulesScoring`, computes its z-scores in them. Returns the position of each cell among its block's
# cells (0 for cells with no block), and, of each block, the z-scores (if computed) and the module UMIs (if
# `module_UMIs`) of the found modules of the block's cells, in the order of `block_cell_indices_per_block`. What isn't
# computed is empty.
function sweep_found_modules_of_block_cells(
    scoring::Union{FoundModules, FoundModulesScoring};
    block_index_per_cell::AbstractVector{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::Maybe{AbstractVector{<:Integer}},
    module_UMIs::Bool,
)::Tuple{Vector{Int}, Vector{Matrix{Float32}}, Vector{Matrix{UInt32}}}
    @assert UMIs_per_gene_per_cell isa AbstractSparseMatrixCSC
    found_modules = scoring isa FoundModulesScoring ? scoring.found_modules : scoring
    n_cells = length(block_index_per_cell)
    block_position_per_cell = zeros(Int, n_cells)
    for block_cell_indices in block_cell_indices_per_block
        for (block_cell_position, cell_index) in enumerate(block_cell_indices)
            block_position_per_cell[cell_index] = block_cell_position
        end
    end

    n_found_modules_per_block = length.(found_modules.found_module_indices_per_block)
    n_cells_per_block = length.(block_cell_indices_per_block)
    z_score_per_found_module_per_block_cell_per_block = if scoring isa FoundModulesScoring
        Matrix{Float32}[
            Matrix{Float32}(undef, n_found_modules, n_block_cells) for
            (n_found_modules, n_block_cells) in zip(n_found_modules_per_block, n_cells_per_block)
        ]
    else
        Matrix{Float32}[]
    end
    module_UMIs_per_found_module_per_block_cell_per_block = if module_UMIs
        Matrix{UInt32}[
            Matrix{UInt32}(undef, n_found_modules, n_block_cells) for
            (n_found_modules, n_block_cells) in zip(n_found_modules_per_block, n_cells_per_block)
        ]
    else
        Matrix{UInt32}[]
    end

    indices_of_swept_cells = indices_of_positive_entries(block_index_per_cell)
    n_swept_cells = length(indices_of_swept_cells)
    max_n_block_modules = maximum(n_found_modules_per_block; init = 0)
    module_UMIs_per_max_found_module_per_worker = Vector{UInt32}[
        Vector{UInt32}(undef, module_UMIs ? 0 : max_n_block_modules) for _ in 1:max_worker_id(n_swept_cells)
    ]
    parallel_foreach_column_wo_rng(
        UMIs_per_gene_per_cell;
        columns = indices_of_swept_cells,
        name = "sweep_found_modules_of_block_cells",
        progress = DebugProgress(n_swept_cells; group = :mcs_loops, desc = "sweep_found_modules_of_block_cells"),
        progress_chunk = 100,
    ) do position, cell_index, UMIs_per_gene
        block_index = block_index_per_cell[cell_index]
        block_cell_position = block_position_per_cell[cell_index]
        gene_index_per_stored = SparseArrays.nonzeroinds(UMIs_per_gene)
        UMIs_per_stored = nonzeros(UMIs_per_gene)
        module_UMIs_per_max_found_module = if module_UMIs
            view(module_UMIs_per_found_module_per_block_cell_per_block[block_index], :, block_cell_position)
        else
            view(module_UMIs_per_max_found_module_per_worker[current_worker_id(position, n_swept_cells)], :)
        end
        if scoring isa FoundModulesScoring
            @views compute_cell_z_score_per_found_module!(
                z_score_per_found_module_per_block_cell_per_block[block_index][:, block_cell_position],
                module_UMIs_per_max_found_module,
                scoring;
                block_index,
                gene_index_per_stored,
                UMIs_per_stored,
                total_UMIs = total_UMIs_per_cell[cell_index],
            )
        else
            sum_cell_UMIs_per_found_module!(
                module_UMIs_per_max_found_module,
                scoring;
                block_index,
                gene_index_per_stored,
                UMIs_per_stored,
            )
        end
        return nothing
    end

    return block_position_per_cell,
    z_score_per_found_module_per_block_cell_per_block,
    module_UMIs_per_found_module_per_block_cell_per_block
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
    return sweep_found_modules_of_block_cells(
        scoring;
        block_index_per_cell,
        block_cell_indices_per_block,
        UMIs_per_gene_per_cell,
        total_UMIs_per_cell,
        module_UMIs = true,
    )
end

# The z-scores of the found modules of each block, of the cells of the block (in the order of
# `block_cell_indices_per_block`). This is one sweep over the cells, in storage order.
function compute_z_score_per_found_module_per_block_cell_per_block(;
    scoring::FoundModulesScoring,
    block_index_per_cell::AbstractVector{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
)::Vector{Matrix{Float32}}
    _, z_score_per_found_module_per_block_cell_per_block, _ = sweep_found_modules_of_block_cells(
        scoring;
        block_index_per_cell,
        block_cell_indices_per_block,
        UMIs_per_gene_per_cell,
        total_UMIs_per_cell,
        module_UMIs = false,
    )
    return z_score_per_found_module_per_block_cell_per_block
end

# The position of each cell among its block's cells (0 for cells with no block), and the UMIs of the found modules of
# each block, of the cells of the block (in the order of `block_cell_indices_per_block`). This is one sweep over the
# cells, in storage order.
function compute_module_UMIs_per_found_module_per_block_cell_per_block(;
    found_modules::FoundModules,
    block_index_per_cell::AbstractVector{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
)::Tuple{Vector{Int}, Vector{Matrix{UInt32}}}
    block_position_per_cell, _, module_UMIs_per_found_module_per_block_cell_per_block =
        sweep_found_modules_of_block_cells(
            found_modules;
            block_index_per_cell,
            block_cell_indices_per_block,
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell = nothing,
            module_UMIs = true,
        )
    return block_position_per_cell, module_UMIs_per_found_module_per_block_cell_per_block
end

# Fill `z_score_per_point` with the punctuated z score of the distance of each point of a group from the group's center,
# in the space of the dimensions (rows) of `value_per_dim_per_column`. The points are the columns `column_per_point`.
# Both are exactly punctuated: a point's distance is from the center of the group's other points, and it is compared
# with the mean and standard deviation of the other points' distances from that same center. A group has at least 4
# points (a metacell has at least `min_cells_in_metacell` cells), since a point's 2 other points are always at the same
# distance from their center. The variance of the other points' distances is floored at its rounding error (see
# `floored_distance_variance`). Return the squared distance of each point from the center of all the points, which is
# valid until the next call with the same `buffers`.
#
# Removing point `i` from a group of `n` points moves the center by `-(x_i - c) / (n - 1)`, so point `i`'s distance from
# it is `n / (n - 1)` times its distance from `c`, and another point `j`'s squared distance from it is
# `d_j^2 + 2 dot(x_j - c, x_i - c) / (n - 1) + d_i^2 / (n - 1)^2`. The dot products are the Gram matrix of the offsets
# from `c`, computed a panel of columns at a time, so the whole group takes `O(n^2 * n_dims)`. This sum cancels: a
# squared distance that should be zero is left with a rounding error of up to about `eps` times the largest squared
# offset, which is why the variance is floored at `PUNCTUATED_VARIANCE_ROUNDING_FACTOR` times that.
function compute_punctuated_distance_z_score_per_point!(
    z_score_per_point::AbstractVector{<:AbstractFloat},
    value_per_dim_per_column::AbstractMatrix{<:AbstractFloat},
    column_per_point::AbstractVector{<:Integer};
    buffers::PunctuatedDistanceBuffers,
)::AbstractVector{Float64}
    n_dims = size(value_per_dim_per_column, 1)
    n_points = length(column_per_point)
    @assert length(z_score_per_point) == n_points
    @assert n_points >= 4

    @views center_per_dim = buffers.center_per_dim[1:n_dims]
    offset_per_dim_per_point = reshape(view(buffers.offset_per_dim_per_point, 1:(n_dims * n_points)), n_dims, n_points)
    @views squared_offset_per_point = buffers.squared_offset_per_point[1:n_points]
    fill!(center_per_dim, 0.0)
    for point_index in 1:n_points
        column_index = column_per_point[point_index]
        @checked_turbo for dim_index in 1:n_dims
            value = Float64(value_per_dim_per_column[dim_index, column_index])
            offset_per_dim_per_point[dim_index, point_index] = value
            center_per_dim[dim_index] += value
        end
    end
    center_per_dim ./= n_points

    @checked_turbo for point_index in 1:n_points
        squared_offset = 0.0
        for dim_index in 1:n_dims
            offset = offset_per_dim_per_point[dim_index, point_index] - center_per_dim[dim_index]
            offset_per_dim_per_point[dim_index, point_index] = offset
            squared_offset += offset * offset
        end
        squared_offset_per_point[point_index] = squared_offset
    end

    max_squared_offset = maximum(squared_offset_per_point)
    for first_point_index in 1:PUNCTUATED_PANEL_WIDTH:n_points
        last_point_index = min(first_point_index + PUNCTUATED_PANEL_WIDTH - 1, n_points)
        n_panel_points = last_point_index - first_point_index + 1
        dot_per_point_per_panel_point = reshape(
            view(buffers.dot_per_point_per_panel_point, 1:(n_points * n_panel_points)),
            n_points,
            n_panel_points,
        )
        mul!(
            dot_per_point_per_panel_point,
            transpose(offset_per_dim_per_point),
            view(offset_per_dim_per_point, :, first_point_index:last_point_index),
        )
        for panel_point_index in 1:n_panel_points
            @views dot_per_point = dot_per_point_per_panel_point[:, panel_point_index]
            point_index = first_point_index + panel_point_index - 1
            z_score_per_point[point_index] =
                punctuated_distance_z_score(squared_offset_per_point, dot_per_point, point_index, max_squared_offset)
        end
    end

    return squared_offset_per_point
end

# The punctuated z score of the point `point_index`, given the squared distance of each point from the center of all the
# points, and the dot product of each point's offset from that center with the offset of the point `point_index`. The
# variance of the other points' distances is floored by `floored_distance_variance` at the `max_squared_offset`'s
# rounding error.
function punctuated_distance_z_score(
    squared_offset_per_point::AbstractVector{Float64},
    dot_per_point::AbstractVector{Float64},
    point_index::Int,
    max_squared_offset::Float64,
)::Float64
    n_points = length(squared_offset_per_point)
    shift_scale = 1.0 / (n_points - 1)
    own_squared_distance = squared_offset_per_point[point_index]
    sum_distances = 0.0
    sum_squared_distances = 0.0
    @checked_turbo for other_point_index in 1:n_points
        squared_distance =
            squared_offset_per_point[other_point_index] +
            2 * shift_scale * dot_per_point[other_point_index] +
            shift_scale * shift_scale * own_squared_distance
        distance = ifelse(other_point_index == point_index, 0.0, sqrt(max(squared_distance, 0.0)))
        sum_distances += distance
        sum_squared_distances += distance * distance
    end
    mean_distance = sum_distances / (n_points - 1)
    variance = floored_distance_variance(
        (sum_squared_distances - sum_distances * mean_distance) / (n_points - 2),
        max_squared_offset,
    )
    if variance == 0
        return 0.0  # All the points are identical.
    end
    own_distance = n_points * shift_scale * sqrt(own_squared_distance)
    return (own_distance - mean_distance) / sqrt(variance)
end

end  # module
