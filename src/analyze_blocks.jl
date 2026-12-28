"""
Do simple blocks analysis.
"""
module AnalyzeBlocks

export compute_module_sharing_at_changed_base_blocks!
export compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block!
export compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_metacell_per_block!
export compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block!
export compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_punctuated_metacells_per_gene_per_base_block!
export compute_matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block!
export compute_matrix_of_correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block!
export compute_matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block!
export compute_matrix_of_is_correlated_with_skeleton_in_neighborhood_per_gene_per_block!
export compute_matrix_of_is_environment_distinct_per_gene_per_block!
export compute_matrix_of_is_environment_marker_per_gene_per_block!
export compute_matrix_of_is_environment_specific_per_gene_per_metacell!
export compute_matrix_of_is_in_environment_per_metacell_per_block!
export compute_matrix_of_is_in_neighborhood_per_block_per_block!
export compute_matrix_of_is_neighborhood_marker_per_gene_per_block!
export compute_matrix_of_linear_fraction_per_gene_per_block!
export compute_matrix_of_log_linear_fraction_per_gene_per_block!
export compute_matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks!
export compute_matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block!
export compute_matrix_of_UMIs_per_gene_per_block!
export compute_vector_of_block_closest_by_pertinent_markers_per_cell!
export compute_vector_of_mean_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_base_block!
export compute_vector_of_n_cells_per_block!
export compute_vector_of_n_environment_cells_per_block!
export compute_vector_of_n_environment_metacells_per_block!
export compute_vector_of_n_metacells_per_block!
export compute_vector_of_n_neighborhood_blocks_per_block!
export compute_vector_of_n_neighborhood_cells_per_block!
export compute_vector_of_n_neighborhood_metacells_per_block!
export compute_vector_of_total_environment_UMIs_per_block!
export compute_vector_of_total_neighborhood_UMIs_per_block!
export compute_vector_of_total_UMIs_per_block!
export compute_blocks_2d_umap_by_metacells!
export compute_blocks_3d_umap_by_metacells!
export compute_vector_of_type_per_block_by_cells!
export compute_vector_of_type_per_block_by_metacells!
export compute_vector_of_type_per_cell_by_blocks!
export compute_vector_of_type_per_metacell_by_blocks!

using Base.Threads
using DataAxesFormats
using LinearAlgebra
using SparseArrays
using StatsBase
using TanayLabUtilities

using ..AnalyzeCells
using ..AnalyzeGenes
using ..Defaults
using ..Contracts

import ..AnalyzeCells.fill_dense_column!
import ..AnalyzeCells.n_neighborhood_cells_per_target_block
import ..AnalyzeGenes.compute_is_marker_per_region_per_gene
import ..AnalyzeGenes.fill_vector_of_is_correlated_with_skeleton_per_gene!
import ..AnalyzeGenes.is_significant_UMIs
import ..AnalyzeGenes.significant_fold
import ..AnalyzeMetacells.new_log_linear_fraction_per_skeleton_per_metacell
import ..ComputeBlocks.fill_centroid_per_skeleton!
import ..Contracts.require_sparse_matrix

# Needed because of JET:
import Metacells.Contracts.base_block_axis
import Metacells.Contracts.block_axis
import Metacells.Contracts.cell_axis
import Metacells.Contracts.gene_axis
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_block
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_cell
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_metacell
import Metacells.Contracts.matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block
import Metacells.Contracts.matrix_of_confusion_by_closest_by_pertinent_markers_per_metacell_per_block
import Metacells.Contracts.matrix_of_correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block
import Metacells.Contracts.matrix_of_correlation_between_base_neighborhood_cells_and_projected_punctuated_metacells_per_gene_per_base_block
import Metacells.Contracts.matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block
import Metacells.Contracts.matrix_of_correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block
import Metacells.Contracts.matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block
import Metacells.Contracts.matrix_of_is_correlated_with_skeleton_in_neighborhood_per_gene_per_block
import Metacells.Contracts.matrix_of_is_environment_distinct_per_gene_per_block
import Metacells.Contracts.matrix_of_is_environment_marker_per_gene_per_block
import Metacells.Contracts.matrix_of_is_environment_specific_per_gene_per_metacell
import Metacells.Contracts.matrix_of_is_in_environment_per_metacell_per_block
import Metacells.Contracts.matrix_of_is_in_neighborhood_per_block_per_block
import Metacells.Contracts.matrix_of_is_neighborhood_marker_per_gene_per_block
import Metacells.Contracts.matrix_of_mean_shared_module_fraction_in_base_neighborhood_cells_at_degraded_base_blocks_per_regulator_per_gene
import Metacells.Contracts.matrix_of_mean_shared_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_regulator_per_gene
import Metacells.Contracts.matrix_of_module_per_gene_per_block
import Metacells.Contracts.matrix_of_linear_fraction_per_gene_per_block
import Metacells.Contracts.matrix_of_linear_fraction_per_gene_per_metacell
import Metacells.Contracts.matrix_of_log_linear_fraction_per_gene_per_block
import Metacells.Contracts.matrix_of_log_linear_fraction_per_gene_per_metacell
import Metacells.Contracts.matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks
import Metacells.Contracts.matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block
import Metacells.Contracts.metacell_axis
import Metacells.Contracts.vector_of_block_closest_by_pertinent_markers_per_cell
import Metacells.Contracts.vector_of_block_per_metacell
import Metacells.Contracts.vector_of_is_excluded_per_cell
import Metacells.Contracts.vector_of_is_excluded_per_gene
import Metacells.Contracts.vector_of_is_lateral_per_gene
import Metacells.Contracts.vector_of_is_marker_per_gene
import Metacells.Contracts.vector_of_is_skeleton_per_gene
import Metacells.Contracts.vector_of_is_regulator_per_gene
import Metacells.Contracts.vector_of_mean_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_base_block
import Metacells.Contracts.vector_of_mean_no_module_fraction_in_base_neighborhood_cells_at_degraded_base_blocks_per_gene
import Metacells.Contracts.vector_of_mean_no_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_gene
import Metacells.Contracts.vector_of_metacell_per_cell
import Metacells.Contracts.vector_of_n_cells_per_block
import Metacells.Contracts.vector_of_n_cells_per_metacell
import Metacells.Contracts.vector_of_n_environment_cells_per_block
import Metacells.Contracts.vector_of_n_environment_metacells_per_block
import Metacells.Contracts.vector_of_n_metacells_per_block
import Metacells.Contracts.vector_of_n_neighborhood_blocks_per_block
import Metacells.Contracts.vector_of_n_neighborhood_cells_per_block
import Metacells.Contracts.vector_of_n_neighborhood_metacells_per_block
import Metacells.Contracts.vector_of_total_UMIs_per_block
import Metacells.Contracts.vector_of_total_UMIs_per_cell
import Metacells.Contracts.vector_of_total_UMIs_per_metacell
import Metacells.Contracts.vector_of_total_environment_UMIs_per_block
import Metacells.Contracts.vector_of_total_neighborhood_UMIs_per_block
import Metacells.Contracts.vector_of_type_per_block
import Metacells.Contracts.vector_of_type_per_cell
import Metacells.Contracts.vector_of_type_per_metacell
import Metacells.Contracts.vector_of_umap_u_per_block
import Metacells.Contracts.vector_of_umap_u_per_metacell
import Metacells.Contracts.vector_of_umap_v_per_block
import Metacells.Contracts.vector_of_umap_v_per_metacell
import Metacells.Contracts.vector_of_umap_w_per_block
import Metacells.Contracts.vector_of_umap_w_per_metacell
import Metacells.Contracts.vector_of_umap_x_per_block
import Metacells.Contracts.vector_of_umap_x_per_metacell
import Metacells.Contracts.vector_of_umap_y_per_block
import Metacells.Contracts.vector_of_umap_y_per_metacell

"""
    function compute_vector_of_n_metacells_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_n_metacells_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [vector_of_block_per_metacell(RequiredInput), vector_of_n_metacells_per_block(CreatedOutput)],
) function compute_vector_of_n_metacells_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_n_metacells_per_block = daf["@ metacell / block =@ >> Count || 0"]
    @barrier daf::DafWriter begin
        n_metacells_per_block = stored_n_metacells_per_block.array
        set_vector!(daf, "block", "n_metacells", n_metacells_per_block; overwrite)
        @debug "Mean metacells in block: $(mean(n_metacells_per_block))" _group = :mcs_results
    end
    return nothing
end

"""
    function compute_vector_of_n_cells_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_n_cells_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_n_cells_per_metacell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_n_cells_per_block(CreatedOutput),
    ],
) function compute_vector_of_n_cells_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_n_cells_per_block = daf["@ metacell : n_cells / block =@ >> Sum type UInt32 || 0"]
    @barrier daf::DafWriter begin
        n_cells_per_block = stored_n_cells_per_block.array
        set_vector!(daf, "block", "n_cells", n_cells_per_block; overwrite)
        @debug "Mean cells in block: $(mean(n_cells_per_block))" _group = :mcs_results
    end
    return nothing
end

"""
    function compute_matrix_of_UMIs_per_gene_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_UMIs_per_gene_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_UMIs_per_gene_per_block(CreatedOutput),
    ],
) function compute_matrix_of_UMIs_per_gene_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_UMIs_per_gene_per_block = daf["@ gene @ metacell :: UMIs |/ block =@ >| Sum type UInt64 || 0"]
    @barrier daf::DafWriter begin
        set_matrix!(daf, "gene", "block", "UMIs", bestify(stored_UMIs_per_gene_per_block.array); overwrite)
    end
    return nothing
end

"""
    function compute_vector_of_total_UMIs_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

The total UMIs of non-excluded genes per block.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [gene_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_gene(RequiredInput),
        matrix_of_UMIs_per_gene_per_block(RequiredInput),
        vector_of_total_UMIs_per_block(CreatedOutput),
    ],
) function compute_vector_of_total_UMIs_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_total_UMIs_per_block = daf["@ block @ gene [ ! is_excluded ] :: UMIs >| Sum"]
    @barrier daf::DafWriter begin
        total_UMIs_per_block = stored_total_UMIs_per_block.array
        set_vector!(daf, "block", "total_UMIs", total_UMIs_per_block; overwrite)
        @debug "Mean total UMIs in block: $(mean(total_UMIs_per_block))" _group = :mcs_results
    end
    return nothing
end

"""
    function compute_matrix_of_linear_fraction_per_gene_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_linear_fraction_per_gene_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [gene_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_gene(RequiredInput),
        matrix_of_UMIs_per_gene_per_block(RequiredInput),
        vector_of_total_UMIs_per_block(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_block(CreatedOutput),
    ],
) function compute_matrix_of_linear_fraction_per_gene_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_indices_of_included_genes = get_query(daf, "@ gene [ ! is_excluded ] : index")
    stored_UMIs_per_block_per_included_gene = daf["@ block @ gene [ ! is_excluded ] :: UMIs"]
    stored_total_included_UMIs_per_block = get_vector(daf, "block", "total_UMIs")

    n_blocks = axis_length(daf, "block")
    n_genes = axis_length(daf, "gene")

    @barrier daf::DafWriter begin
        UMIs_per_block_per_included_gene = plain_array(stored_UMIs_per_block_per_included_gene)
        total_included_UMIs_per_block = plain_array(stored_total_included_UMIs_per_block)
        linear_fraction_per_block_per_gene = zeros(Float32, n_blocks, n_genes)
        @views linear_fraction_per_block = linear_fraction_per_block_per_gene[:, stored_indices_of_included_genes.array]
        @. linear_fraction_per_block = UMIs_per_block_per_included_gene / total_included_UMIs_per_block

        set_matrix!(daf, "block", "gene", "linear_fraction", bestify(linear_fraction_per_block_per_gene); overwrite)
    end

    return nothing
end

"""
    function compute_matrix_of_log_linear_fraction_per_gene_per_block!(
        daf::DafWriter;
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_log_linear_fraction_per_gene_per_block`](@ref). This adds the `gene_fraction_regularization`
to deal with zero fractions.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [gene_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        matrix_of_linear_fraction_per_gene_per_block(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_block(CreatedOutput),
    ],
) function compute_matrix_of_log_linear_fraction_per_gene_per_block!(
    daf::DafWriter;
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    fraction_per_gene_per_block = get_matrix(daf, "gene", "block", "linear_fraction")
    n_blocks = axis_length(daf, "block")
    @barrier daf::DafWriter begin
        empty_dense_matrix!(
            daf,
            "gene",
            "block",
            "log_linear_fraction",
            Float32;
            overwrite,
        ) do log_fraction_per_gene_per_block
            parallel_foreach_column_wo_rng(
                fraction_per_gene_per_block;
                name = "log_linear_fraction_per_gene_per_block",
                progress = DebugProgress(n_blocks; group = :mcs_loops, desc = "log_linear_fraction_per_gene_per_block"),
            ) do _, block_index, fraction_per_gene
                fill_column!(log_fraction_per_gene_per_block, block_index) do log_fraction_per_gene
                    fill_dense_column!(log_fraction_per_gene, fraction_per_gene)
                    @checked_turbo for gene_index in eachindex(log_fraction_per_gene)
                        log_fraction_per_gene[gene_index] =
                            log2(log_fraction_per_gene[gene_index] + gene_fraction_regularization)
                    end
                    return nothing
                end
                return nothing
            end
            return nothing
        end
    end
    return nothing
end

"""
    function compute_matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block!(
        daf::DafWriter;
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block`](@ref), the root mean square
of the Euclidean skeleton genes fractions distance between each metacell and the metacells of each block. The block's
own metacells are included. Reducing this over each block's metacells (see
[`compute_matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks!`](@ref)) gives the root mean square distance
between the blocks.

The distance uses the log (base 2) of the fractions, using the `gene_fraction_regularization` to handle zero fractions.
Unlike other fold factors, this does not require each gene to be based on at least `MIN_SIGNIFICANT_GENE_UMIS`.
Counting such a gene as zero would make metacells with fewer UMIs seem closer to all other metacells. Instead, the high
`gene_fraction_regularization` reduces the effect of these genes.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_is_skeleton_per_gene(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_metacell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block(CreatedOutput),
    ],
) function compute_matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block!(
    daf::DafWriter;
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    log_linear_fraction_per_skeleton_per_metacell =
        new_log_linear_fraction_per_skeleton_per_metacell(daf; gene_fraction_regularization)
    stored_block_index_per_metacell = get_query(daf, "@ metacell : block : index")
    n_blocks = axis_length(daf, "block")

    @barrier daf::DafWriter begin
        n_skeletons, n_metacells = size(log_linear_fraction_per_skeleton_per_metacell)
        metacell_indices_per_block = collect_group_members(stored_block_index_per_metacell.array; n_groups = n_blocks)
        rms_distance_per_metacell_per_block = Matrix{Float32}(undef, n_metacells, n_blocks)
        n_workers = max_worker_id(n_blocks)
        centroid_per_skeleton_per_worker = undef_vectors_per_worker(Float64, n_skeletons, n_workers)
        squared_distance_per_metacell_per_worker = undef_vectors_per_worker(Float64, n_metacells, n_workers)
        parallel_loop_wo_rng(
            1:n_blocks;
            name = "rms_euclidean_skeleton_fold_distance_per_metacell_per_block",
            progress = DebugProgress(
                n_blocks;
                group = :mcs_loops,
                desc = "rms_euclidean_skeleton_fold_distance_per_metacell_per_block",
            ),
        ) do block_index
            block_metacell_indices = metacell_indices_per_block[block_index]
            worker_id = current_worker_id(block_index, n_blocks)
            centroid_per_skeleton = centroid_per_skeleton_per_worker[worker_id]
            squared_distance_per_metacell = squared_distance_per_metacell_per_worker[worker_id]
            fill_centroid_per_skeleton!(
                centroid_per_skeleton,
                log_linear_fraction_per_skeleton_per_metacell,
                block_metacell_indices,
            )

            @checked_turbo for metacell_index in 1:n_metacells
                squared_distance = 0.0
                for skeleton_index in 1:n_skeletons
                    difference =
                        Float64(log_linear_fraction_per_skeleton_per_metacell[skeleton_index, metacell_index]) -
                        centroid_per_skeleton[skeleton_index]
                    squared_distance += difference * difference
                end
                squared_distance_per_metacell[metacell_index] = squared_distance
            end

            # The mean squared distance from the block's metacells is the squared distance from their centroid plus
            # their mean squared distance from it.
            block_variance = 0.0
            for metacell_index in block_metacell_indices
                block_variance += squared_distance_per_metacell[metacell_index]
            end
            block_variance /= length(block_metacell_indices)

            @checked_turbo for metacell_index in 1:n_metacells
                rms_distance_per_metacell_per_block[metacell_index, block_index] =
                    Float32(sqrt(squared_distance_per_metacell[metacell_index] + block_variance))
            end
            return nothing
        end

        set_matrix!(
            daf,
            "metacell",
            "block",
            "rms_euclidean_skeleton_fold_distance",
            rms_distance_per_metacell_per_block;
            overwrite,
        )
    end
    return nothing
end

"""
    function compute_matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks`](@ref), the root mean square of the
Euclidean skeleton genes fractions distance between the metacells of the blocks. This is the root of the mean of the
squares of [`matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block`](@ref) over the metacells of each
block. The diagonal is the root mean square distance between the metacells inside each block.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks(CreatedOutput),
    ],
) function compute_matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks!(
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    stored_rms_distance_per_metacell_per_block =
        get_matrix(daf, "metacell", "block", "rms_euclidean_skeleton_fold_distance")
    stored_block_index_per_metacell = get_query(daf, "@ metacell : block : index")
    n_blocks = axis_length(daf, "block")

    @barrier daf::DafWriter begin
        rms_distance_per_metacell_per_block = plain_array(stored_rms_distance_per_metacell_per_block)
        metacell_indices_per_block = collect_group_members(stored_block_index_per_metacell.array; n_groups = n_blocks)
        rms_distance_per_block_per_block = Matrix{Float32}(undef, n_blocks, n_blocks)
        for (block_index, metacell_indices) in enumerate(metacell_indices_per_block)
            for other_block_index in 1:n_blocks
                sum_squared_distance = 0.0
                for metacell_index in metacell_indices
                    sum_squared_distance +=
                        Float64(rms_distance_per_metacell_per_block[metacell_index, other_block_index])^2
                end
                rms_distance_per_block_per_block[block_index, other_block_index] =
                    sqrt(sum_squared_distance / length(metacell_indices))
            end
        end

        set_matrix!(
            daf,
            "block",
            "block",
            "rms_euclidean_skeleton_fold_distance",
            rms_distance_per_block_per_block;
            overwrite,
        )
    end
    return nothing
end

"""
    compute_vector_of_block_closest_by_pertinent_markers_per_cell!(
        daf::DafWriter;
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_block_closest_by_pertinent_markers_per_cell`](@ref). This is the block with the minimal
Euclidean distance between the log of the fractions of the pertinent (non-lateral) marker genes in the cell and in the
block, adding the `gene_fraction_regularization`.

Unlike other fold factors, this does not require each gene to be based on at least `MIN_SIGNIFICANT_GENE_UMIS`. A single
cell has few UMIs of each gene, so such a floor would ignore most of them. Instead, the high
`gene_fraction_regularization` reduces the effect of genes with few UMIs.

An excluded cell has no closest block (the empty string).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [gene_axis(RequiredInput), cell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_cell(OptionalInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_block(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_block_closest_by_pertinent_markers_per_cell(CreatedOutput),
    ],
) function compute_vector_of_block_closest_by_pertinent_markers_per_cell!(
    daf::DafWriter;
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    n_cells = axis_length(daf, "cell")
    stored_is_excluded_per_cell = get_vector(daf, "cell", "is_excluded"; default = false)
    stored_total_UMIs_per_cell = get_vector(daf, "cell", "total_UMIs")
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_is_lateral_per_gene = get_vector(daf, "gene", "is_lateral")
    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    stored_linear_fraction_per_block_per_pertinent_marker =
        daf["@ block @ gene [ is_marker & ! is_lateral ] :: linear_fraction"]
    name_per_block = axis_vector(daf, "block")

    @barrier daf::DafWriter begin
        indices_of_included_cells = findall(.!plain_array(stored_is_excluded_per_cell))

        total_UMIs_per_cell = plain_array(densify(stored_total_UMIs_per_cell))
        is_pertinent_marker_per_gene =
            plain_array(stored_is_marker_per_gene) .& .!plain_array(stored_is_lateral_per_gene)
        indices_of_pertinent_markers = findall(is_pertinent_marker_per_gene)
        pertinent_marker_position_per_gene = zeros(Int32, length(is_pertinent_marker_per_gene))
        pertinent_marker_position_per_gene[indices_of_pertinent_markers] .= 1:length(indices_of_pertinent_markers)

        UMIs_per_gene_per_cell = stored_UMIs_per_gene_per_cell.array
        require_sparse_matrix(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)

        linear_fraction_per_block_per_pertinent_marker = stored_linear_fraction_per_block_per_pertinent_marker.array
        closest_block_strips = ClosestBlockStrips(
            plain_array(densify(linear_fraction_per_block_per_pertinent_marker));
            gene_fraction_regularization,
        )

        closest_block_index_per_included_cell = closest_block_index_per_cell(;
            UMIs_per_gene_per_cell,
            cell_indices = indices_of_included_cells,
            total_UMIs_per_cell,
            pertinent_marker_position_per_gene,
            closest_block_strips,
            gene_fraction_regularization,
            name = "closest_block_per_cell",
        )

        closest_block_name_per_cell = fill("", n_cells)
        closest_block_name_per_cell[indices_of_included_cells] .= name_per_block[closest_block_index_per_included_cell]
        set_vector!(daf, "cell", "block.closest_by_pertinent_markers", closest_block_name_per_cell; overwrite)
    end

    return nothing
end

# The number of blocks of a strip, whose scores of a cell `strip_of_product` keeps in registers, and the number of
# cells whose closest blocks are searched together. A tile's cells read each strip of the blocks once for all of them.
const CLOSEST_BLOCK_STRIP_BLOCKS = 32
const CLOSEST_BLOCK_TILE_CELLS = 256

# The `log2(1 + fraction / regularization)` of each pertinent marker in each block, in strips of
# `CLOSEST_BLOCK_STRIP_BLOCKS` blocks, and the squared norm of each block, for `foreach_closest_block_tile`.
struct ClosestBlockStrips
    shifted_log_linear_fraction_per_block_per_pertinent_marker::StripMajorMatrix{Float32, CLOSEST_BLOCK_STRIP_BLOCKS}
    squared_norm_per_block::Vector{Float64}
end

function ClosestBlockStrips(
    linear_fraction_per_block_per_pertinent_marker::AbstractMatrix{<:Real};
    gene_fraction_regularization::Float32,
)::ClosestBlockStrips
    shifted_log_linear_fraction_per_block_per_pertinent_marker = StripMajorMatrix(
        linear_fraction_per_block_per_pertinent_marker;
        strip_rows = CLOSEST_BLOCK_STRIP_BLOCKS,
    ) do linear_fraction
        return Float32(log2(1 + linear_fraction / gene_fraction_regularization))
    end
    return ClosestBlockStrips(
        shifted_log_linear_fraction_per_block_per_pertinent_marker,
        squared_norm_per_row(shifted_log_linear_fraction_per_block_per_pertinent_marker),
    )
end

# The buffers of a worker of `foreach_closest_block_tile`. The entries are a tile's stored pertinent markers, in the
# order of its cells, and within each cell in the order of the markers. The weight of an entry is the marker's
# `-2 log2(1 + fraction / regularization)` in the cell. If the sweep keeps the full columns, the tile's stored genes
# and their UMIs are all the stored entries of its cells, in the same order. Otherwise they are empty.
struct ClosestBlockTileBuffers
    first_entry_per_cell::Vector{Int}
    marker_position_per_entry::Vector{Int32}
    weight_per_entry::Vector{Float32}
    best_score_per_cell::Vector{Float64}
    best_block_index_per_cell::Vector{Int32}
    first_tile_stored_per_cell::Vector{Int}
    gene_index_per_tile_stored::Vector{UInt32}
    UMIs_per_tile_stored::Vector{UInt32}
end

function ClosestBlockTileBuffers(; max_n_stored::Integer, full_columns::Bool)::ClosestBlockTileBuffers
    max_n_tile_stored = full_columns ? max_n_stored : 0
    return ClosestBlockTileBuffers(
        Vector{Int}(undef, CLOSEST_BLOCK_TILE_CELLS + 1),
        Vector{Int32}(undef, max_n_stored),
        Vector{Float32}(undef, max_n_stored),
        Vector{Float64}(undef, CLOSEST_BLOCK_TILE_CELLS),
        Vector{Int32}(undef, CLOSEST_BLOCK_TILE_CELLS),
        Vector{Int}(undef, CLOSEST_BLOCK_TILE_CELLS + 1),
        Vector{UInt32}(undef, max_n_tile_stored),
        Vector{UInt32}(undef, max_n_tile_stored),
    )
end

# The index of the block whose pertinent markers are closest to each of the cells, in the order of the `cell_indices`.
# The distances use `log2(1 + fraction / regularization)`. This differs from `log2(fraction + regularization)` by the
# same constant for every entry, so the Euclidean distances are the same, but zero fractions stay zero, and the work for
# a cell is proportional to its non-zero UMIs of the pertinent markers. The squared distance to a block is
# `|cell|^2 + |block|^2 - 2 dot(cell, block)`. The `|cell|^2` term is the same for all blocks, so it is skipped. Each
# cell's score of a block sums its markers in the order of their positions, so the result doesn't depend on the tiles
# or the strips.
function closest_block_index_per_cell(;
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    cell_indices::AbstractVector{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    pertinent_marker_position_per_gene::AbstractVector{<:Integer},
    closest_block_strips::ClosestBlockStrips,
    gene_fraction_regularization::Float32,
    name::AbstractString,
)::Vector{Int32}
    closest_block_index_per_position = Vector{Int32}(undef, length(cell_indices))
    foreach_closest_block_tile(;
        UMIs_per_gene_per_cell,
        cell_indices,
        total_UMIs_per_cell,
        pertinent_marker_position_per_gene,
        closest_block_strips,
        gene_fraction_regularization,
        name,
    ) do positions, _, buffers
        closest_block_index_per_position[positions] .= view(buffers.best_block_index_per_cell, 1:length(positions))
        return nothing
    end
    return closest_block_index_per_position
end

# Find the closest block of each of the cells of the `cell_indices`, as `closest_block_index_per_cell` does, reading
# each cell once, a tile of `CLOSEST_BLOCK_TILE_CELLS` cells at a time. Call the `action` for each tile with the
# positions of its cells in the `cell_indices`, the worker's id (up to `max_worker_id` of `n_closest_block_tiles`), and
# the worker's `ClosestBlockTileBuffers`. Their first `best_block_index_per_cell` are the closest blocks of the tile's
# cells. If `full_columns`, they also hold the stored entries of the tile's cells, for
# `closest_block_tile_cell_column`.
function foreach_closest_block_tile(
    action::Function;
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    cell_indices::AbstractVector{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    pertinent_marker_position_per_gene::AbstractVector{<:Integer},
    closest_block_strips::ClosestBlockStrips,
    gene_fraction_regularization::Float32,
    full_columns::Bool = false,
    name::AbstractString,
)::Nothing
    n_cells = length(cell_indices)
    n_blocks = length(closest_block_strips.squared_norm_per_block)
    if n_cells > 0 && n_blocks == 0
        error("no blocks to pick the closest block from\nfor the cells: $(n_cells)")
    end
    n_tiles = n_closest_block_tiles(n_cells)

    canonical_UMIs_per_gene_per_cell = canonical_array(UMIs_per_gene_per_cell)
    @assert canonical_UMIs_per_gene_per_cell isa SparseArrays.AbstractSparseMatrixCSC
    if full_columns
        @assert size(canonical_UMIs_per_gene_per_cell, 1) <= typemax(UInt32)
    end
    colptr = SparseArrays.getcolptr(canonical_UMIs_per_gene_per_cell)
    max_n_stored = 0
    for tile_index in 1:n_tiles
        n_stored = 0
        for position in closest_block_tile_positions(tile_index, n_cells)
            cell_index = cell_indices[position]
            n_stored += colptr[cell_index + 1] - colptr[cell_index]
        end
        max_n_stored = max(max_n_stored, n_stored)
    end

    buffers_per_worker =
        ClosestBlockTileBuffers[ClosestBlockTileBuffers(; max_n_stored, full_columns) for _ in 1:max_worker_id(n_tiles)]
    with_column_reader_per_worker(
        UMIs_per_gene_per_cell;
        n_positions = n_tiles,
        columns = cell_indices,
    ) do column_reader_per_worker
        parallel_loop_wo_rng(
            1:n_tiles;
            name,
            progress = DebugProgress(n_tiles; group = :mcs_loops, desc = name),
        ) do tile_index
            worker_id = current_worker_id(tile_index, n_tiles)
            positions = closest_block_tile_positions(tile_index, n_cells)
            buffers = buffers_per_worker[worker_id]
            collect_closest_block_tile_entries!(
                buffers;
                column_reader = column_reader_per_worker[worker_id],
                cell_indices = view(cell_indices, positions),
                total_UMIs_per_cell,
                pertinent_marker_position_per_gene,
                gene_fraction_regularization,
                full_columns,
            )
            score_closest_block_tile!(buffers; n_cells = length(positions), closest_block_strips)
            action(positions, worker_id, buffers)
            return nothing
        end
        return nothing
    end

    return nothing
end

# The number of tiles of `foreach_closest_block_tile` for `n_cells` cells.
function n_closest_block_tiles(n_cells::Integer)::Int
    return cld(n_cells, CLOSEST_BLOCK_TILE_CELLS)
end

# The positions in the `cell_indices` of `foreach_closest_block_tile` of the cells of a tile.
function closest_block_tile_positions(tile_index::Integer, n_cells::Integer)::UnitRange{Int}
    return ((tile_index - 1) * CLOSEST_BLOCK_TILE_CELLS + 1):min(tile_index * CLOSEST_BLOCK_TILE_CELLS, n_cells)
end

# The stored genes and their UMIs of the cell at the `cell_position` in its tile, from the `buffers` of a
# `foreach_closest_block_tile` that keeps the full columns.
function closest_block_tile_cell_column(
    buffers::ClosestBlockTileBuffers,
    cell_position::Integer,
)::Tuple{AbstractVector{UInt32}, AbstractVector{UInt32}}
    tile_stored_range =
        buffers.first_tile_stored_per_cell[cell_position]:(buffers.first_tile_stored_per_cell[cell_position + 1] - 1)
    return view(buffers.gene_index_per_tile_stored, tile_stored_range),
    view(buffers.UMIs_per_tile_stored, tile_stored_range)
end

# Collect the stored pertinent markers of the cells of a tile, with their weights, and if `full_columns`, all their
# stored entries.
function collect_closest_block_tile_entries!(
    buffers::ClosestBlockTileBuffers;
    column_reader::ColumnReader,
    cell_indices::AbstractVector{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    pertinent_marker_position_per_gene::AbstractVector{<:Integer},
    gene_fraction_regularization::Float32,
    full_columns::Bool,
)::Nothing
    first_entry_per_cell = buffers.first_entry_per_cell
    marker_position_per_entry = buffers.marker_position_per_entry
    weight_per_entry = buffers.weight_per_entry
    first_tile_stored_per_cell = buffers.first_tile_stored_per_cell
    gene_index_per_tile_stored = buffers.gene_index_per_tile_stored
    UMIs_per_tile_stored = buffers.UMIs_per_tile_stored

    n_entries = 0
    n_tile_stored = 0
    for (cell_position, cell_index) in enumerate(cell_indices)
        first_entry_per_cell[cell_position] = n_entries + 1
        column = read_column(column_reader, cell_index)
        gene_index_per_stored = SparseArrays.nonzeroinds(column)
        UMIs_per_stored = nonzeros(column)
        if full_columns
            first_tile_stored_per_cell[cell_position] = n_tile_stored + 1
            tile_stored_range = (n_tile_stored + 1):(n_tile_stored + length(UMIs_per_stored))
            gene_index_per_tile_stored[tile_stored_range] .= gene_index_per_stored
            UMIs_per_tile_stored[tile_stored_range] .= UMIs_per_stored
            n_tile_stored += length(UMIs_per_stored)
        end
        scale = 1.0f0 / (total_UMIs_per_cell[cell_index] * gene_fraction_regularization)
        @inbounds for stored_index in eachindex(UMIs_per_stored)
            marker_position = pertinent_marker_position_per_gene[gene_index_per_stored[stored_index]]
            if marker_position > 0
                n_entries += 1
                marker_position_per_entry[n_entries] = marker_position
                weight_per_entry[n_entries] = -2 * log2(1 + UMIs_per_stored[stored_index] * scale)
            end
        end
    end
    first_entry_per_cell[length(cell_indices) + 1] = n_entries + 1
    first_tile_stored_per_cell[length(cell_indices) + 1] = n_tile_stored + 1

    return nothing
end

# Score each block for the first `n_cells` cells of a tile, a strip of blocks at a time, keeping the first block of the
# lowest score of each cell.
function score_closest_block_tile!(
    buffers::ClosestBlockTileBuffers;
    n_cells::Integer,
    closest_block_strips::ClosestBlockStrips,
)::Nothing
    first_entry_per_cell = buffers.first_entry_per_cell
    marker_position_per_entry = buffers.marker_position_per_entry
    weight_per_entry = buffers.weight_per_entry
    best_score_per_cell = buffers.best_score_per_cell
    best_block_index_per_cell = buffers.best_block_index_per_cell
    shifted_log_linear_fraction_per_block_per_pertinent_marker =
        closest_block_strips.shifted_log_linear_fraction_per_block_per_pertinent_marker
    squared_norm_per_block = closest_block_strips.squared_norm_per_block
    n_blocks = length(squared_norm_per_block)

    for strip_index in 1:n_strips(shifted_log_linear_fraction_per_block_per_pertinent_marker)
        block_offset = (strip_index - 1) * CLOSEST_BLOCK_STRIP_BLOCKS
        n_strip_blocks = min(CLOSEST_BLOCK_STRIP_BLOCKS, n_blocks - block_offset)
        squared_norm_per_strip_block = ntuple(Val(CLOSEST_BLOCK_STRIP_BLOCKS)) do strip_block_index
            return if strip_block_index <= n_strip_blocks
                squared_norm_per_block[block_offset + strip_block_index]
            else
                0.0
            end
        end
        for cell_position in 1:n_cells
            entries = first_entry_per_cell[cell_position]:(first_entry_per_cell[cell_position + 1] - 1)
            score_per_strip_block = strip_of_product(
                shifted_log_linear_fraction_per_block_per_pertinent_marker,
                strip_index,
                squared_norm_per_strip_block,
                view(marker_position_per_entry, entries),
                view(weight_per_entry, entries),
            )
            first_strip_block_index = 1
            if strip_index == 1
                best_score_per_cell[cell_position] = score_per_strip_block[1]
                best_block_index_per_cell[cell_position] = 1
                first_strip_block_index = 2
            end
            for strip_block_index in first_strip_block_index:n_strip_blocks
                score = score_per_strip_block[strip_block_index]
                if score < best_score_per_cell[cell_position]
                    best_score_per_cell[cell_position] = score
                    best_block_index_per_cell[cell_position] = block_offset + strip_block_index
                end
            end
        end
    end

    return nothing
end

"""
    compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block!(
        daf::DafWriter;
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block`](@ref).
$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [cell_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_block_closest_by_pertinent_markers_per_cell(RequiredInput),
        matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block(CreatedOutput),
    ],
) function compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block!(
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    n_blocks = axis_length(daf, "block")

    stored_closest_block_index_per_grouped_cell =
        get_query(daf, "@ cell [ metacell ] : block.closest_by_pertinent_markers : index")
    stored_original_block_index_per_grouped_cell = get_query(daf, "@ cell : metacell ?? : block : index")

    @barrier daf::DafWriter begin
        closest_block_index_per_grouped_cell = stored_closest_block_index_per_grouped_cell.array
        original_block_index_per_grouped_cell = stored_original_block_index_per_grouped_cell.array
        n_grouped_cells = length(closest_block_index_per_grouped_cell)

        confusion_per_other_block_per_original_block = zeros(UInt32, n_blocks, n_blocks)
        for (closest_block_index, original_block_index) in
            zip(closest_block_index_per_grouped_cell, original_block_index_per_grouped_cell)
            confusion_per_other_block_per_original_block[closest_block_index, original_block_index] += 1
        end

        set_matrix!(
            daf,
            "block",
            "block",
            "confusion_by_closest_by_pertinent_markers",
            confusion_per_other_block_per_original_block;
            overwrite,
        )

        n_stable_cells =
            sum(confusion_per_other_block_per_original_block[diagind(confusion_per_other_block_per_original_block)])

        @debug "Stable cells: $(n_stable_cells) ($(percent(n_stable_cells, n_grouped_cells)))" _group = :mcs_results
    end

    return nothing
end

"""
    compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_metacell_per_block!(
        daf::DafWriter;
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_confusion_by_closest_by_pertinent_markers_per_metacell_per_block`](@ref).
$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [cell_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_closest_by_pertinent_markers_per_cell(RequiredInput),
        matrix_of_confusion_by_closest_by_pertinent_markers_per_metacell_per_block(CreatedOutput),
    ],
) function compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_metacell_per_block!(
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    n_metacells = axis_length(daf, "metacell")
    n_blocks = axis_length(daf, "block")

    stored_closest_block_index_per_grouped_cell =
        get_query(daf, "@ cell [ metacell ] : block.closest_by_pertinent_markers : index")
    stored_metacell_index_per_grouped_cell = daf["@ cell [ metacell ] : metacell : index"]

    confusion_per_metacell_per_block = zeros(UInt32, n_metacells, n_blocks)
    @barrier begin
        for (closest_block_index, metacell_index) in
            zip(stored_closest_block_index_per_grouped_cell.array, stored_metacell_index_per_grouped_cell.array)
            confusion_per_metacell_per_block[metacell_index, closest_block_index] += 1
        end
    end

    set_matrix!(
        daf,
        "metacell",
        "block",
        "confusion_by_closest_by_pertinent_markers",
        confusion_per_metacell_per_block;
        overwrite,
    )
    return nothing
end

"""
    compute_matrix_of_is_in_neighborhood_per_block_per_block!(
        daf::DafWriter;
        min_neighbour_confusion_fractions::AbstractFloat = $(DEFAULT.min_neighbour_confusion_fractions),
        min_blocks_in_neighborhood::Integer = $(DEFAULT.min_blocks_in_neighborhood),
        min_metacells_in_neighborhood::Integer = $(DEFAULT.min_metacells_in_neighborhood),
        min_total_UMIs_in_neighborhood::Integer = $(DEFAULT.min_total_UMIs_in_neighborhood),
        max_blocks_in_neighborhood::Integer = $(DEFAULT.max_blocks_in_neighborhood),
        max_metacells_in_neighborhood::Integer = $(DEFAULT.max_metacells_in_neighborhood)
        max_total_UMIs_in_neighborhood::Integer = $(DEFAULT.max_total_UMIs_in_neighborhood),
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_is_in_neighborhood_per_block_per_block`](@ref).

  - We normalize the confusion matrix between blocks so that each column sums to 1 (that is, we look at the fraction of
    the cells of each block that are confused with each other block).
  - We then make it symmetric by adding it to its transpose.

For each block, we sort all blocks by the normalized symmetric confusion score. To break ties (especially for zero
confusion), we use the root mean square distance between the blocks. We then pick the first few blocks to be in the
neighborhood.

  - All blocks that have a symmetric normalized confusion fraction of at least `min_neighbour_confusion_fractions` are
    included, but we stop if we exceed `max_blocks_in_neighborhood`, `max_metacells_in_neighborhood`, or
    `max_total_UMIs_in_neighborhood`.
  - If we didn't reach `min_blocks_in_neighborhood`, `min_metacells_in_neighborhood` or
    `min_total_UMIs_in_neighborhood`, we keep adding blocks even if their symmetric normalized confusion fraction is
    low (even zero).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput)],
    data = [
        vector_of_n_cells_per_block(RequiredInput),
        matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block(RequiredInput),
        vector_of_total_UMIs_per_block(RequiredInput),
        vector_of_n_metacells_per_block(RequiredInput),
        matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(CreatedOutput),
    ],
) function compute_matrix_of_is_in_neighborhood_per_block_per_block!(
    daf::DafWriter;
    min_neighbour_confusion_fractions::AbstractFloat = 0.01,
    min_blocks_in_neighborhood::Integer = 5,
    min_metacells_in_neighborhood::Integer = 20,
    min_total_UMIs_in_neighborhood::Integer = 2_000_000,
    max_blocks_in_neighborhood::Integer = 100,
    max_metacells_in_neighborhood::Integer = 400,
    max_total_UMIs_in_neighborhood::Integer = 40_000_000,
    overwrite::Bool = false,
)::Nothing
    @assert 0 < min_blocks_in_neighborhood < max_blocks_in_neighborhood
    @assert 0 < min_metacells_in_neighborhood < max_metacells_in_neighborhood
    @assert 0 < min_total_UMIs_in_neighborhood < max_total_UMIs_in_neighborhood

    n_blocks = axis_length(daf, "block")
    name_per_block = axis_vector(daf, "block")

    stored_n_cells_per_block = get_vector(daf, "block", "n_cells")
    stored_rms_euclidean_skeleton_fold_distance_per_block_per_block =
        get_matrix(daf, "block", "block", "rms_euclidean_skeleton_fold_distance")
    stored_n_metacells_per_block = get_vector(daf, "block", "n_metacells")
    stored_total_UMIs_per_block = get_vector(daf, "block", "total_UMIs")
    stored_confusion_per_other_block_per_original_block =
        get_matrix(daf, "block", "block", "confusion_by_closest_by_pertinent_markers")

    is_in_neighborhood_per_other_block_per_base_block = zeros(Bool, n_blocks, n_blocks)

    @barrier begin
        n_cells_per_block = plain_array(stored_n_cells_per_block)
        rms_euclidean_skeleton_fold_distance_per_block_per_block =
            plain_array(stored_rms_euclidean_skeleton_fold_distance_per_block_per_block)
        n_metacells_per_block = plain_array(stored_n_metacells_per_block)
        total_UMIs_per_block = plain_array(stored_total_UMIs_per_block)
        confusion_per_other_block_per_original_block = plain_array(stored_confusion_per_other_block_per_original_block)

        confusion_fraction_per_block_per_block =
            Float32.(confusion_per_other_block_per_original_block ./ transpose(n_cells_per_block))
        confusion_fraction_per_block_per_block .+= transpose(confusion_fraction_per_block_per_block)

        n_workers = max_worker_id(n_blocks)
        priority_per_other_block_per_worker =
            Vector{Tuple{Float32, Float32}}[Vector{Tuple{Float32, Float32}}(undef, n_blocks) for _ in 1:n_workers]
        ordered_block_indices_per_worker = Vector{Int}[Vector{Int}(undef, n_blocks) for _ in 1:n_workers]

        parallel_loop_wo_rng(
            1:n_blocks;
            progress = DebugProgress(n_blocks; group = :mcs_loops, desc = "is_in_neighborhood_per_block_per_block"),
        ) do base_block_index
            worker_id = current_worker_id(base_block_index, n_blocks)
            priority_per_other_block = priority_per_other_block_per_worker[worker_id]
            ordered_block_indices = ordered_block_indices_per_worker[worker_id]
            @views confusion_fraction_per_other_block = confusion_fraction_per_block_per_block[:, base_block_index]
            @views fold_distance_per_other_block =
                rms_euclidean_skeleton_fold_distance_per_block_per_block[:, base_block_index]

            for block_index in 1:n_blocks
                priority_per_other_block[block_index] = (
                    -confusion_fraction_per_other_block[block_index],
                    Float32(fold_distance_per_other_block[block_index]),
                )
            end
            # A sort key only (approved): it orders the base block first, and is never stored.
            priority_per_other_block[base_block_index] = (-Inf32, -Inf32)
            sortperm!(ordered_block_indices, priority_per_other_block)

            n_neighborhood_blocks = 0
            n_neighborhood_metacells = 0
            neighborhood_total_UMIs = UInt64(0)

            while n_neighborhood_blocks < n_blocks
                next_block_index = ordered_block_indices[n_neighborhood_blocks + 1]

                if (
                    n_neighborhood_blocks >= min_blocks_in_neighborhood &&
                    n_neighborhood_metacells >= min_metacells_in_neighborhood &&
                    neighborhood_total_UMIs >= min_total_UMIs_in_neighborhood
                ) && (
                    confusion_fraction_per_other_block[next_block_index] < min_neighbour_confusion_fractions ||
                    n_neighborhood_blocks > max_blocks_in_neighborhood ||
                    n_neighborhood_metacells > max_metacells_in_neighborhood ||
                    neighborhood_total_UMIs > max_total_UMIs_in_neighborhood
                )
                    break
                end

                n_neighborhood_blocks += 1
                is_in_neighborhood_per_other_block_per_base_block[next_block_index, base_block_index] = true
                n_neighborhood_metacells += n_metacells_per_block[next_block_index]
                neighborhood_total_UMIs += total_UMIs_per_block[next_block_index]
            end

            @debug (
                "Neighborhood: $(name_per_block[base_block_index])" *
                " Blocks: $(n_neighborhood_blocks)" *
                " Metacells: $(n_neighborhood_metacells)" *
                " Covered M-UMIs: $(neighborhood_total_UMIs / 1e6)"
            ) _group = :mcs_details
            @assert n_neighborhood_blocks >= min(min_blocks_in_neighborhood, n_blocks)
            @assert n_neighborhood_metacells >= min_metacells_in_neighborhood
            @assert neighborhood_total_UMIs >= min_total_UMIs_in_neighborhood
            return nothing
        end
    end

    set_matrix!(
        daf,
        "block",
        "block",
        "is_in_neighborhood",
        is_in_neighborhood_per_other_block_per_base_block;
        overwrite,
    )
    return nothing
end

"""
    function compute_vector_of_n_neighborhood_blocks_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_n_neighborhood_blocks_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput)],
    data = [
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        vector_of_n_neighborhood_blocks_per_block(CreatedOutput),
    ],
) function compute_vector_of_n_neighborhood_blocks_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_n_neighborhood_blocks_per_block = daf["@ block @ block :: is_in_neighborhood >- Sum type UInt32"]
    @barrier daf::DafWriter begin
        n_neighborhood_blocks_per_block = stored_n_neighborhood_blocks_per_block.array
        set_vector!(daf, "block", "n_neighborhood_blocks", n_neighborhood_blocks_per_block; overwrite)
        @debug "Mean blocks in neighborhood: $(mean(n_neighborhood_blocks_per_block))" _group = :mcs_results
    end
    return nothing
end

"""
    function compute_vector_of_n_neighborhood_metacells_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_n_neighborhood_metacells_per_block`](@ref)

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput)],
    data = [
        vector_of_n_metacells_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        vector_of_n_neighborhood_metacells_per_block(CreatedOutput),
    ],
) function compute_vector_of_n_neighborhood_metacells_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    compute_vector_of_neighborhood_something_per_block(
        daf;
        overwrite,
        vector_property = "n_metacells",
        matrix_property = "n_neighborhood_metacells",
        result_name = "metacells",
        result_type = UInt32,
    )
    return nothing
end

"""
    function compute_vector_of_n_neighborhood_cells_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

The total number of cells in the metacells of the blocks of the neighborhood centered at a block.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput)],
    data = [
        vector_of_n_cells_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        vector_of_n_neighborhood_cells_per_block(CreatedOutput),
    ],
) function compute_vector_of_n_neighborhood_cells_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    compute_vector_of_neighborhood_something_per_block(
        daf;
        overwrite,
        vector_property = "n_cells",
        matrix_property = "n_neighborhood_cells",
        result_name = "cells",
        result_type = UInt32,
    )
    return nothing
end

"""
    function compute_vector_of_total_neighborhood_UMIs_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_total_neighborhood_UMIs_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput)],
    data = [
        vector_of_total_UMIs_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        vector_of_total_neighborhood_UMIs_per_block(CreatedOutput),
    ],
) function compute_vector_of_total_neighborhood_UMIs_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    compute_vector_of_neighborhood_something_per_block(
        daf;
        overwrite,
        vector_property = "total_UMIs",
        matrix_property = "total_neighborhood_UMIs",
        result_name = "total UMIs",
        result_type = UInt64,
    )
    return nothing
end

Base.@nospecializeinfer function compute_vector_of_neighborhood_something_per_block(
    @nospecialize(daf::DafWriter);
    overwrite::Bool = false,
    vector_property::AbstractString,
    matrix_property::AbstractString,
    result_name::AbstractString,
    result_type::Type{<:Unsigned},
)::Nothing
    n_blocks = axis_length(daf, "block")

    stored_value_per_block = get_vector(daf, "block", vector_property)
    stored_is_in_neighborhood_per_other_block_per_base_block = get_matrix(daf, "block", "block", "is_in_neighborhood")

    neighborhood_value_per_block = Vector{result_type}(undef, n_blocks)
    @barrier begin
        value_per_block = plain_array(stored_value_per_block)
        is_in_neighborhood_per_other_block_per_base_block =
            plain_array(stored_is_in_neighborhood_per_other_block_per_base_block)
        parallel_loop_wo_rng(
            1:n_blocks;
            progress = DebugProgress(n_blocks; group = :mcs_loops, desc = "$(matrix_property)_per_block"),
        ) do block_index
            @views is_in_neighborhood_per_other_block =
                is_in_neighborhood_per_other_block_per_base_block[:, block_index]
            neighborhood_value_per_block[block_index] =
                masked_sum(eltype(neighborhood_value_per_block), is_in_neighborhood_per_other_block, value_per_block)
            return nothing
        end
    end

    set_vector!(daf, "block", matrix_property, neighborhood_value_per_block; overwrite)
    @debug "Mean $(result_name) in neighborhood: $(mean(neighborhood_value_per_block))" _group = :mcs_results
    return nothing
end

# The sum of the `values` where `is_included` is true, accumulated in `result_type`.
function masked_sum(
    ::Type{R},
    is_included::AbstractVector{Bool},
    values::AbstractVector{<:Integer},
)::R where {R <: Unsigned}
    total = zero(R)
    @inbounds for index in eachindex(is_included, values)
        total += ifelse(is_included[index], R(values[index]), zero(R))
    end
    return total
end

"""
    function compute_vector_of_n_environment_metacells_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_n_environment_metacells_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        matrix_of_is_in_environment_per_metacell_per_block(RequiredInput),
        vector_of_n_environment_metacells_per_block(CreatedOutput),
    ],
) function compute_vector_of_n_environment_metacells_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_n_environment_metacells_per_block = daf["@ metacell @ block :: is_in_environment >- Sum type UInt32"]
    @barrier daf::DafWriter begin
        n_environment_metacells_per_block = stored_n_environment_metacells_per_block.array
        set_vector!(daf, "block", "n_environment_metacells", n_environment_metacells_per_block; overwrite)
        @debug "Mean metacells in environment: $(mean(n_environment_metacells_per_block))" _group = :mcs_results
    end
    return nothing
end

"""
    function compute_vector_of_n_environment_cells_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_n_environment_cells_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        vector_of_n_cells_per_metacell(RequiredInput),
        matrix_of_is_in_environment_per_metacell_per_block(RequiredInput),
        vector_of_n_environment_cells_per_block(CreatedOutput),
    ],
) function compute_vector_of_n_environment_cells_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    compute_vector_of_environment_something_per_block(
        daf;
        overwrite,
        vector_property = "n_cells",
        result_property = "n_environment_cells",
        result_name = "cells",
        result_type = UInt32,
    )
    return nothing
end

"""
    function compute_vector_of_total_environment_UMIs_per_block!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_total_environment_UMIs_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        vector_of_total_UMIs_per_metacell(RequiredInput),
        matrix_of_is_in_environment_per_metacell_per_block(RequiredInput),
        vector_of_total_environment_UMIs_per_block(CreatedOutput),
    ],
) function compute_vector_of_total_environment_UMIs_per_block!(daf::DafWriter; overwrite::Bool = false)::Nothing
    compute_vector_of_environment_something_per_block(
        daf;
        overwrite,
        vector_property = "total_UMIs",
        result_property = "total_environment_UMIs",
        result_name = "total UMIs",
        result_type = UInt64,
    )
    return nothing
end

Base.@nospecializeinfer function compute_vector_of_environment_something_per_block(
    @nospecialize(daf::DafWriter);
    overwrite::Bool = false,
    vector_property::AbstractString,
    result_property::AbstractString,
    result_name::AbstractString,
    result_type::Type{<:Unsigned},
)::Nothing
    n_blocks = axis_length(daf, "block")

    stored_value_per_metacell = get_vector(daf, "metacell", vector_property)
    stored_is_in_environment_per_metacell_per_block = get_matrix(daf, "metacell", "block", "is_in_environment")

    environment_value_per_block = Vector{result_type}(undef, n_blocks)
    @barrier begin
        value_per_metacell = plain_array(stored_value_per_metacell)
        is_in_environment_per_metacell_per_block = plain_array(stored_is_in_environment_per_metacell_per_block)
        parallel_loop_wo_rng(
            1:n_blocks;
            progress = DebugProgress(n_blocks; group = :mcs_loops, desc = "$(result_property)_per_block"),
        ) do block_index
            @views is_in_environment_per_metacell = is_in_environment_per_metacell_per_block[:, block_index]
            environment_value_per_block[block_index] =
                masked_sum(eltype(environment_value_per_block), is_in_environment_per_metacell, value_per_metacell)
            return nothing
        end
    end

    set_vector!(daf, "block", result_property, environment_value_per_block; overwrite)
    @debug "Mean $(result_name) in environment: $(mean(environment_value_per_block))" _group = :mcs_results
    return nothing
end

"""
    compute_matrix_of_is_neighborhood_marker_per_gene_per_block!(
        daf::DafWriter;
        min_marker_gene_max_fraction::AbstractFloat = 2 ^ -13.5,
        min_marker_gene_range_fold::Real = 1.0,
        min_marker_quantile::Real = 0.1,
        min_significant_gene_UMIs::Integer = $(DEFAULT.min_significant_gene_UMIs),
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_is_neighborhood_marker_per_gene_per_block`](@ref).

We only consider genes which are markers in the overall population. We then apply the criteria of
[`compute_vector_of_is_marker_per_gene!`](@ref) but only looking at the metacells in each neighborhood.
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_is_neighborhood_marker_per_gene_per_block(CreatedOutput),
    ],
) function compute_matrix_of_is_neighborhood_marker_per_gene_per_block!(
    daf::DafWriter;
    min_marker_gene_max_fraction::AbstractFloat = 2 ^ -13.5,
    min_marker_gene_range_fold::Real = 1.0,
    min_marker_quantile::Real = 0.1,
    min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    n_blocks = axis_length(daf, "block")

    stored_is_in_neighborhood_per_other_block_per_base_block = get_matrix(daf, "block", "block", "is_in_neighborhood")
    stored_block_index_per_metacell = get_query(daf, "@ metacell : block : index")

    @barrier daf::DafWriter begin
        is_in_neighborhood_per_other_block_per_base_block =
            plain_array(stored_is_in_neighborhood_per_other_block_per_base_block)
        block_index_per_metacell = stored_block_index_per_metacell.array
        indices_of_neighborhood_metacells_per_block = Vector{Int}[
            findall(is_in_neighborhood_per_other_block_per_base_block[block_index_per_metacell, block_index]) for
            block_index in 1:n_blocks
        ]

        is_neighborhood_marker_per_gene_per_block = compute_is_region_marker_per_gene_per_block(
            daf;
            indices_of_region_metacells_per_block = indices_of_neighborhood_metacells_per_block,
            progress_desc = "is_neighborhood_marker_per_gene_per_block",
            min_marker_gene_max_fraction,
            min_marker_gene_range_fold,
            min_marker_quantile,
            min_significant_gene_UMIs,
            gene_fraction_regularization,
        )
        set_matrix!(
            daf,
            "gene",
            "block",
            "is_neighborhood_marker",
            bestify(is_neighborhood_marker_per_gene_per_block);
            overwrite,
        )
        @debug "Mean markers in neighborhood: $(sum(is_neighborhood_marker_per_gene_per_block) / n_blocks)" _group =
            :mcs_results
    end
    return nothing
end

"""
    compute_matrix_of_is_environment_marker_per_gene_per_block!(
        daf::DafWriter;
        min_marker_gene_max_fraction::AbstractFloat = 2 ^ -13.5,
        min_marker_gene_range_fold::Real = 1.0,
        min_marker_quantile::Real = 0.1,
        min_significant_gene_UMIs::Integer = $(DEFAULT.min_significant_gene_UMIs),
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_is_environment_marker_per_gene_per_block`](@ref).

We only consider genes which are markers in the overall population. We then apply the criteria of
[`compute_vector_of_is_marker_per_gene!`](@ref) but only looking at the metacells in each environment.
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        matrix_of_is_in_environment_per_metacell_per_block(RequiredInput),
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_is_environment_marker_per_gene_per_block(CreatedOutput),
    ],
) function compute_matrix_of_is_environment_marker_per_gene_per_block!(
    daf::DafWriter;
    min_marker_gene_max_fraction::AbstractFloat = 2 ^ -13.5,
    min_marker_gene_range_fold::Real = 1.0,
    min_marker_quantile::Real = 0.1,
    min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    n_blocks = axis_length(daf, "block")

    stored_is_in_environment_per_metacell_per_block = get_matrix(daf, "metacell", "block", "is_in_environment")

    @barrier daf::DafWriter begin
        is_in_environment_per_metacell_per_block = plain_array(stored_is_in_environment_per_metacell_per_block)
        indices_of_environment_metacells_per_block =
            Vector{Int}[findall(is_in_environment_per_metacell_per_block[:, block_index]) for block_index in 1:n_blocks]

        is_environment_marker_per_gene_per_block = compute_is_region_marker_per_gene_per_block(
            daf;
            indices_of_region_metacells_per_block = indices_of_environment_metacells_per_block,
            progress_desc = "is_environment_marker_per_gene_per_block",
            min_marker_gene_max_fraction,
            min_marker_gene_range_fold,
            min_marker_quantile,
            min_significant_gene_UMIs,
            gene_fraction_regularization,
        )
        set_matrix!(
            daf,
            "gene",
            "block",
            "is_environment_marker",
            bestify(is_environment_marker_per_gene_per_block);
            overwrite,
        )
        @debug "Mean markers in environment: $(sum(is_environment_marker_per_gene_per_block) / n_blocks)" _group =
            :mcs_results
    end
    return nothing
end

# Whether each gene is a marker in the region (neighborhood or environment) of each block. This applies the criteria of
# `compute_vector_of_is_marker_per_gene!` to the metacells of each region, considering only the genes which are markers
# in the overall population.
Base.@nospecializeinfer function compute_is_region_marker_per_gene_per_block(
    @nospecialize(daf::DafReader);
    indices_of_region_metacells_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    progress_desc::AbstractString,
    min_marker_gene_max_fraction::AbstractFloat,
    min_marker_gene_range_fold::Real,
    min_marker_quantile::Real,
    min_significant_gene_UMIs::Integer,
    gene_fraction_regularization::AbstractFloat,
)::Matrix{Bool}
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    is_region_marker_per_gene_per_block = zeros(Bool, axis_length(daf, "gene"), axis_length(daf, "block"))
    @barrier daf::DafReader begin
        indices_of_markers = findall(plain_array(stored_is_marker_per_gene))
        is_marker_per_block_per_marker = compute_is_marker_per_region_per_gene(
            daf;
            indices_of_genes = indices_of_markers,
            indices_of_metacells_per_region = indices_of_region_metacells_per_block,
            progress_desc,
            min_marker_gene_max_fraction,
            min_marker_gene_range_fold,
            min_marker_quantile,
            min_significant_gene_UMIs,
            gene_fraction_regularization,
        )
        is_region_marker_per_gene_per_block[indices_of_markers, :] .= transpose(is_marker_per_block_per_marker)
    end
    return is_region_marker_per_gene_per_block
end

"""
    compute_matrix_of_is_environment_distinct_per_gene_per_block!(
        daf::DafWriter;
        min_distinct_gene_max_fraction::AbstractFloat = 2 ^ -14.5,
        min_distinct_gene_mean_fold::Real = 2,
        min_significant_gene_UMIs::Integer = $(DEFAULT.min_significant_gene_UMIs),
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_is_environment_distinct_per_gene_per_block`](@ref). A gene is distinct in the environment
if:

  - It has a maximal expression level of at least `min_distinct_gene_max_fraction`.
  - When comparing its fold factor compared to its median expression level in the population, then the mean fold factor
    in the environment is at least `min_distinct_gene_mean_fold`. This is not the absolute fold, that is, we only look
    for genes which are stronger than the population as a whole, not weaker. As usual, we only consider the fold factor
    of a metacell if it is based on at least `min_significant_gene_UMIs`, counting the metacell UMIs of the gene plus
    the median expression normalized to the metacell size. Otherwise it counts as zero in the mean.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        matrix_of_is_in_environment_per_metacell_per_block(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_is_environment_distinct_per_gene_per_block(CreatedOutput),
    ],
) function compute_matrix_of_is_environment_distinct_per_gene_per_block!(
    daf::DafWriter;
    min_distinct_gene_max_fraction::AbstractFloat = 2 ^ -14.5,
    min_distinct_gene_mean_fold::Real = 2,
    min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
    overwrite::Bool = false,
)::Nothing
    @assert min_significant_gene_UMIs >= 0
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)

    n_genes = axis_length(daf, "gene")
    n_blocks = axis_length(daf, "block")

    stored_is_in_environment_per_metacell_per_block = get_matrix(daf, "metacell", "block", "is_in_environment")
    stored_total_UMIs_per_metacell = get_vector(daf, "metacell", "total_UMIs")
    stored_median_log_linear_fraction_per_gene = daf["@ metacell @ gene :: log_linear_fraction >- Median"]
    stored_linear_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "linear_fraction")
    stored_log_linear_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "log_linear_fraction")
    stored_UMIs_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "UMIs")
    n_metacells = axis_length(daf, "metacell")

    is_environment_distinct_per_block_per_gene = Matrix{Bool}(undef, n_blocks, n_genes)

    @barrier begin
        is_in_environment_per_metacell_per_block = plain_array(stored_is_in_environment_per_metacell_per_block)
        indices_of_environment_metacells_per_block =
            Vector{Int}[findall(is_in_environment_per_metacell_per_block[:, block_index]) for block_index in 1:n_blocks]

        total_UMIs_per_metacell = plain_array(stored_total_UMIs_per_metacell)
        median_log_linear_fraction_per_gene = stored_median_log_linear_fraction_per_gene.array
        @assert_vector(median_log_linear_fraction_per_gene, n_genes)
        median_fraction_per_gene = 2 .^ median_log_linear_fraction_per_gene .- gene_fraction_regularization

        n_workers = max_worker_id(n_genes)
        UMIs_per_metacell_per_worker = undef_vectors_per_worker(Float32, n_metacells, n_workers)
        linear_fraction_per_metacell_per_worker = undef_vectors_per_worker(Float32, n_metacells, n_workers)

        # Each gene's columns are read once, and the gene is then tested in each block's environment.
        with_column_reader_per_worker(
            stored_linear_fraction_per_metacell_per_gene;
            n_positions = n_genes,
        ) do linear_fraction_reader_per_worker
            with_column_reader_per_worker(
                stored_log_linear_fraction_per_metacell_per_gene;
                n_positions = n_genes,
            ) do log_linear_fraction_reader_per_worker
                parallel_foreach_column_wo_rng(
                    stored_UMIs_per_metacell_per_gene;
                    name = "is_environment_distinct_per_gene_per_block",
                    progress = DebugProgress(
                        n_genes;
                        group = :mcs_loops,
                        desc = "is_environment_distinct_per_gene_per_block",
                    ),
                ) do position, gene_index, UMIs_per_metacell_column
                    worker_id = current_worker_id(position, n_genes)
                    UMIs_per_metacell = UMIs_per_metacell_per_worker[worker_id]
                    linear_fraction_per_metacell = linear_fraction_per_metacell_per_worker[worker_id]
                    fill_dense_column!(UMIs_per_metacell, UMIs_per_metacell_column)
                    fill_dense_column!(
                        linear_fraction_per_metacell,
                        read_column(linear_fraction_reader_per_worker[worker_id], gene_index),
                    )
                    fill_is_environment_distinct_per_block!(;
                        is_environment_distinct_per_block = view(
                            is_environment_distinct_per_block_per_gene,
                            :,
                            gene_index,
                        ),
                        indices_of_environment_metacells_per_block,
                        total_UMIs_per_metacell,
                        UMIs_per_metacell,
                        linear_fraction_per_metacell,
                        log_linear_fraction_per_metacell = read_column(
                            log_linear_fraction_reader_per_worker[worker_id],
                            gene_index,
                        ),
                        median_log_linear_fraction = median_log_linear_fraction_per_gene[gene_index],
                        median_fraction = median_fraction_per_gene[gene_index],
                        min_distinct_gene_max_fraction,
                        min_distinct_gene_mean_fold,
                        min_significant_gene_UMIs,
                    )
                    return nothing
                end
                return nothing
            end
            return nothing
        end
    end

    is_environment_distinct_per_gene_per_block = permutedims(is_environment_distinct_per_block_per_gene)

    set_matrix!(
        daf,
        "gene",
        "block",
        "is_environment_distinct",
        bestify(is_environment_distinct_per_gene_per_block);
        overwrite,
    )

    @debug "Mean distincts in environment: $(sum(is_environment_distinct_per_gene_per_block) / n_blocks)" _group =
        :mcs_results

    return nothing
end

# Whether one gene is distinct in each block's environment, given its values in all the metacells. An insignificant fold
# counts as zero in the mean.
function fill_is_environment_distinct_per_block!(;
    is_environment_distinct_per_block::AbstractVector{Bool},
    indices_of_environment_metacells_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    UMIs_per_metacell::AbstractVector{<:AbstractFloat},
    linear_fraction_per_metacell::AbstractVector{<:AbstractFloat},
    log_linear_fraction_per_metacell::AbstractVector{<:AbstractFloat},
    median_log_linear_fraction::AbstractFloat,
    median_fraction::AbstractFloat,
    min_distinct_gene_max_fraction::AbstractFloat,
    min_distinct_gene_mean_fold::Real,
    min_significant_gene_UMIs::Integer,
)::Nothing
    for (block_index, indices_of_environment_metacells) in enumerate(indices_of_environment_metacells_per_block)
        total_fold = 0.0
        max_linear_fraction = 0.0f0
        @inbounds for metacell_index in indices_of_environment_metacells
            total_fold += significant_fold(
                log_linear_fraction_per_metacell[metacell_index],
                median_log_linear_fraction,
                UMIs_per_metacell[metacell_index],
                median_fraction,
                total_UMIs_per_metacell[metacell_index],
                min_significant_gene_UMIs,
            )
            max_linear_fraction = max(max_linear_fraction, linear_fraction_per_metacell[metacell_index])
        end
        is_environment_distinct_per_block[block_index] =
            total_fold / length(indices_of_environment_metacells) >= min_distinct_gene_mean_fold &&
            max_linear_fraction >= min_distinct_gene_max_fraction
    end
    return nothing
end

"""
    compute_matrix_of_is_environment_specific_per_gene_per_metacell!(
        daf::DafWriter;
        min_rare_gene_fold_factor::AbstractFloat = $(DEFAULT.min_rare_gene_fold_factor),
        min_significant_gene_UMIs::Integer = $(DEFAULT.min_significant_gene_UMIs),
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_is_environment_specific_per_gene_per_metacell`](@ref). A gene is specific in a metacell if:

  - It is not a lateral gene.
  - It is a marker in the metacell's block environment which is not correlated with any skeleton gene in that
    environment. Such genes are not captured by the correlation-based gene modules, so identifying them lets us preserve
    rare behaviors that are expressed in only a few metacells.
  - The fold factor (in either direction) between its expression in the metacell and its median expression across the
    metacells in the block's environment is at least `min_rare_gene_fold_factor`. As usual, we only consider the fold
    factor if it is based on at least `min_significant_gene_UMIs`, counting the metacell UMIs of the gene plus the
    environment median normalized to the metacell size.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_is_lateral_per_gene(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_is_in_environment_per_metacell_per_block(RequiredInput),
        matrix_of_is_environment_marker_per_gene_per_block(RequiredInput),
        matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block(RequiredInput),
        matrix_of_is_environment_specific_per_gene_per_metacell(CreatedOutput),
    ],
) function compute_matrix_of_is_environment_specific_per_gene_per_metacell!(  # NOT COMPILED
    daf::DafWriter;
    min_rare_gene_fold_factor::AbstractFloat = 2.0,
    min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
    overwrite::Bool = false,
)::Nothing
    @assert min_rare_gene_fold_factor >= 0
    @assert min_significant_gene_UMIs >= 0
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)

    n_genes = axis_length(daf, "gene")
    n_metacells = axis_length(daf, "metacell")
    n_blocks = axis_length(daf, "block")

    stored_is_lateral_per_gene = get_vector(daf, "gene", "is_lateral")
    stored_is_in_environment_per_metacell_per_block = get_matrix(daf, "metacell", "block", "is_in_environment")
    stored_is_environment_marker_per_block_per_gene = get_matrix(daf, "block", "gene", "is_environment_marker")
    stored_is_correlated_with_skeleton_in_environment_per_block_per_gene =
        get_matrix(daf, "block", "gene", "is_correlated_with_skeleton_in_environment")
    stored_block_index_per_metacell = get_query(daf, "@ metacell : block : index")
    stored_total_UMIs_per_metacell = get_vector(daf, "metacell", "total_UMIs")
    stored_UMIs_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "UMIs")
    stored_linear_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "linear_fraction")
    stored_log_linear_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "log_linear_fraction")

    is_environment_specific_per_metacell_per_gene = zeros(Bool, n_metacells, n_genes)
    @barrier begin
        is_in_environment_per_metacell_per_block = plain_array(stored_is_in_environment_per_metacell_per_block)
        is_candidate_per_block_per_gene = Matrix{Bool}(undef, n_blocks, n_genes)
        is_candidate_per_block_per_gene .=
            plain_array(stored_is_environment_marker_per_block_per_gene) .&
            .!transpose(plain_array(stored_is_lateral_per_gene))
        is_candidate_per_block_per_gene .&=
            .!plain_array(stored_is_correlated_with_skeleton_in_environment_per_block_per_gene)

        fill_is_environment_specific_per_metacell_per_gene!(;
            is_environment_specific_per_metacell_per_gene,
            is_candidate_per_block_per_gene,
            indices_of_environment_metacells_per_block = Vector{Int}[
                findall(is_in_environment_per_metacell_per_block[:, block_index]) for block_index in 1:n_blocks
            ],
            indices_of_metacells_per_block = collect_group_members(
                stored_block_index_per_metacell.array;
                n_groups = n_blocks,
            ),
            total_UMIs_per_metacell = plain_array(stored_total_UMIs_per_metacell),
            UMIs_per_metacell_per_gene = stored_UMIs_per_metacell_per_gene,
            linear_fraction_per_metacell_per_gene = stored_linear_fraction_per_metacell_per_gene,
            log_linear_fraction_per_metacell_per_gene = stored_log_linear_fraction_per_metacell_per_gene,
            min_rare_gene_fold_factor,
            min_significant_gene_UMIs,
            gene_fraction_regularization,
        )
    end

    set_matrix!(
        daf,
        "metacell",
        "gene",
        "is_environment_specific",
        bestify(is_environment_specific_per_metacell_per_gene);
        overwrite,
    )
    @debug (
        "Mean specific genes per metacell: " * "$(sum(is_environment_specific_per_metacell_per_gene) / n_metacells)"
    ) _group = :mcs_results
    return nothing
end

# Each candidate gene's columns are read once. In each block where it is a candidate, its median is over the block's
# environment metacells, and it is tested in the block's own metacells. Each gene writes its own column.
function fill_is_environment_specific_per_metacell_per_gene!(;  # NOT COMPILED
    is_environment_specific_per_metacell_per_gene::AbstractMatrix{Bool},
    is_candidate_per_block_per_gene::AbstractMatrix{Bool},
    indices_of_environment_metacells_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    indices_of_metacells_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    UMIs_per_metacell_per_gene::AbstractMatrix{U},
    linear_fraction_per_metacell_per_gene::AbstractMatrix{F},
    log_linear_fraction_per_metacell_per_gene::AbstractMatrix{<:AbstractFloat},
    min_rare_gene_fold_factor::AbstractFloat,
    min_significant_gene_UMIs::Integer,
    gene_fraction_regularization::Float32,
)::Nothing where {U <: Integer, F <: AbstractFloat}
    n_metacells = length(total_UMIs_per_metacell)
    n_blocks = size(is_candidate_per_block_per_gene, 1)
    indices_of_candidate_genes = findall(vec(any(is_candidate_per_block_per_gene; dims = 1)))
    n_candidate_genes = length(indices_of_candidate_genes)

    n_workers = max_worker_id(n_candidate_genes)
    UMIs_per_metacell_per_worker = undef_vectors_per_worker(U, n_metacells, n_workers)
    linear_fraction_per_metacell_per_worker = undef_vectors_per_worker(F, n_metacells, n_workers)
    environment_linear_fraction_per_worker =
        undef_vectors_per_worker(F, maximum(length, indices_of_environment_metacells_per_block), n_workers)

    with_column_reader_per_worker(
        linear_fraction_per_metacell_per_gene;
        n_positions = n_candidate_genes,
        columns = indices_of_candidate_genes,
    ) do linear_fraction_reader_per_worker
        with_column_reader_per_worker(
            log_linear_fraction_per_metacell_per_gene;
            n_positions = n_candidate_genes,
            columns = indices_of_candidate_genes,
        ) do log_linear_fraction_reader_per_worker
            parallel_foreach_column_wo_rng(
                UMIs_per_metacell_per_gene;
                columns = indices_of_candidate_genes,
                name = "is_environment_specific_per_gene_per_metacell",
                progress = DebugProgress(
                    n_candidate_genes;
                    group = :mcs_loops,
                    desc = "is_environment_specific_per_gene_per_metacell",
                ),
            ) do position, gene_index, UMIs_per_metacell_column
                worker_id = current_worker_id(position, n_candidate_genes)
                UMIs_per_metacell = UMIs_per_metacell_per_worker[worker_id]
                linear_fraction_per_metacell = linear_fraction_per_metacell_per_worker[worker_id]
                fill_dense_column!(UMIs_per_metacell, UMIs_per_metacell_column)
                fill_dense_column!(
                    linear_fraction_per_metacell,
                    read_column(linear_fraction_reader_per_worker[worker_id], gene_index),
                )
                log_linear_fraction_per_metacell =
                    read_column(log_linear_fraction_reader_per_worker[worker_id], gene_index)
                environment_linear_fraction_buffer = environment_linear_fraction_per_worker[worker_id]

                for block_index in 1:n_blocks
                    if is_candidate_per_block_per_gene[block_index, gene_index]
                        indices_of_environment_metacells = indices_of_environment_metacells_per_block[block_index]
                        @views environment_linear_fraction =
                            environment_linear_fraction_buffer[1:length(indices_of_environment_metacells)]
                        @inbounds for (environment_position, metacell_index) in
                                      enumerate(indices_of_environment_metacells)
                            environment_linear_fraction[environment_position] =
                                linear_fraction_per_metacell[metacell_index]
                        end
                        median_linear_fraction = median!(environment_linear_fraction)
                        log_median_linear_fraction = log2(median_linear_fraction + gene_fraction_regularization)
                        @inbounds for metacell_index in indices_of_metacells_per_block[block_index]
                            fold = log_linear_fraction_per_metacell[metacell_index] - log_median_linear_fraction
                            is_environment_specific_per_metacell_per_gene[metacell_index, gene_index] =
                                abs(fold) >= min_rare_gene_fold_factor && is_significant_UMIs(
                                    UMIs_per_metacell[metacell_index],
                                    median_linear_fraction,
                                    total_UMIs_per_metacell[metacell_index],
                                    min_significant_gene_UMIs,
                                )
                        end
                    end
                end
                return nothing
            end
            return nothing
        end
        return nothing
    end

    return nothing
end

"""
    compute_matrix_of_is_correlated_with_skeleton_in_neighborhood_per_gene_per_block!(
        daf::DafWriter;
        min_gene_correlation::AbstractFloat = function_default(
            compute_vector_of_is_correlated_with_skeleton_per_gene!,
            :min_gene_correlation,
        ),
        min_gene_correlation_quantile::AbstractFloat = function_default(
            compute_vector_of_is_correlated_with_skeleton_per_gene!,
            :min_gene_correlation_quantile,
        ),
        genes_correlation_window::Integer = function_default(
            compute_vector_of_is_correlated_with_skeleton_per_gene!,
            :genes_correlation_window,
        ),
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_is_correlated_with_skeleton_in_neighborhood_per_gene_per_block`](@ref). This just invokes
[`compute_vector_of_is_correlated_with_skeleton_per_gene!`](@ref) for the metacells in each neighborhood.
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_skeleton_per_gene(RequiredInput),
        vector_of_n_neighborhood_metacells_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_is_correlated_with_skeleton_in_neighborhood_per_gene_per_block(CreatedOutput),
    ],
) function compute_matrix_of_is_correlated_with_skeleton_in_neighborhood_per_gene_per_block!(  # NOT COMPILED
    daf::DafWriter;
    min_gene_correlation::AbstractFloat = function_default(
        compute_vector_of_is_correlated_with_skeleton_per_gene!,
        :min_gene_correlation,
    ),
    min_gene_correlation_quantile::AbstractFloat = function_default(
        compute_vector_of_is_correlated_with_skeleton_per_gene!,
        :min_gene_correlation_quantile,
    ),
    genes_correlation_window::Integer = function_default(
        compute_vector_of_is_correlated_with_skeleton_per_gene!,
        :genes_correlation_window,
    ),
    overwrite::Bool = false,
)::Nothing
    n_genes = axis_length(daf, "gene")
    n_blocks = axis_length(daf, "block")
    n_metacells = axis_length(daf, "metacell")

    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_is_skeleton_per_gene = get_vector(daf, "gene", "is_skeleton")
    stored_log_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "log_linear_fraction")
    stored_is_in_neighborhood_per_other_block_per_base_block = get_matrix(daf, "block", "block", "is_in_neighborhood")
    stored_block_index_per_metacell = get_query(daf, "@ metacell : block : index")
    stored_n_neighborhood_metacells_per_block = get_vector(daf, "block", "n_neighborhood_metacells")

    @barrier daf::DafWriter begin
        indices_of_markers = findall(plain_array(stored_is_marker_per_gene))
        n_markers = length(indices_of_markers)

        indices_of_skeletons = findall(plain_array(stored_is_skeleton_per_gene))
        n_skeletons = length(indices_of_skeletons)

        log_fraction_per_metacell_per_gene = plain_array(stored_log_fraction_per_metacell_per_gene)

        is_in_neighborhood_per_other_block_per_base_block =
            plain_array(stored_is_in_neighborhood_per_other_block_per_base_block)
        block_index_per_metacell = stored_block_index_per_metacell.array

        is_correlated_with_skeleton_in_neighborhood_per_gene_per_block = zeros(Bool, n_genes, n_blocks)

        n_neighborhood_metacells_per_block = plain_array(stored_n_neighborhood_metacells_per_block)
        max_n_neighborhood_metacells = maximum(n_neighborhood_metacells_per_block)

        is_in_neighborhood_per_metacell_per_worker =
            BitVector[BitVector(undef, n_metacells) for _ in 1:max_worker_id(n_blocks)]
        tmp_per_marker_per_worker = Matrix{Float32}(undef, n_markers, max_worker_id(n_blocks))
        correlation_per_skeleton_per_marker_per_worker =
            Matrix{Float32}[Matrix{Float32}(undef, n_skeletons, n_markers) for _ in 1:max_worker_id(n_blocks)]
        zero_correlation_buffers_per_worker = ZeroCorrelationBuffers[
            ZeroCorrelationBuffers(;
                n_rows = max_n_neighborhood_metacells,
                n_left_columns = n_skeletons,
                n_right_columns = n_markers,
            ) for _ in 1:max_worker_id(n_blocks)
        ]
        scratch_per_marker_per_worker =
            Vector{Float32}[Vector{Float32}(undef, n_markers) for _ in 1:max_worker_id(n_blocks)]
        scratch_markers_window_per_worker =
            Vector{Float32}[Vector{Float32}(undef, genes_correlation_window) for _ in 1:max_worker_id(n_blocks)]

        indices_of_neighborhood_metacells_per_worker =
            Vector{Int}[Vector{Int}(undef, max_n_neighborhood_metacells) for _ in 1:max_worker_id(n_blocks)]

        parallel_loop_wo_rng(
            1:n_blocks;
            weights = n_neighborhood_metacells_per_block,
            progress = DebugProgress(
                sum(n_neighborhood_metacells_per_block);
                group = :mcs_loops,
                desc = "is_correlated_with_skeleton_in_neighborhood_per_gene_per_block",
            ),
        ) do block_index
            worker_id = current_worker_id(block_index, n_blocks)
            @views tmp_per_marker = tmp_per_marker_per_worker[:, worker_id]
            correlation_per_skeleton_per_marker = correlation_per_skeleton_per_marker_per_worker[worker_id]
            zero_correlation_buffers = zero_correlation_buffers_per_worker[worker_id]
            scratch_per_marker = scratch_per_marker_per_worker[worker_id]
            scratch_marker_window = scratch_markers_window_per_worker[worker_id]

            @views is_in_neighborhood_per_other_block =
                is_in_neighborhood_per_other_block_per_base_block[:, block_index]
            is_in_neighborhood_per_metacell = is_in_neighborhood_per_metacell_per_worker[worker_id]
            is_in_neighborhood_per_metacell .=
                getindex.(Ref(is_in_neighborhood_per_other_block), block_index_per_metacell)

            indices_of_max_neighborhood_metacells = indices_of_neighborhood_metacells_per_worker[worker_id]
            n_neighborhood_metacells = 0
            @foreach_true_index is_in_neighborhood_per_metacell metacell_index begin
                n_neighborhood_metacells += 1
                indices_of_max_neighborhood_metacells[n_neighborhood_metacells] = metacell_index
            end
            @assert n_neighborhood_metacells == n_neighborhood_metacells_per_block[block_index]
            @views indices_of_neighborhood_metacells = indices_of_max_neighborhood_metacells[1:n_neighborhood_metacells]

            @views is_correlated_with_skeleton_in_neighborhood_per_gene =
                is_correlated_with_skeleton_in_neighborhood_per_gene_per_block[:, block_index]

            fill_vector_of_is_correlated_with_skeleton_per_gene!(;
                min_gene_correlation,
                min_gene_correlation_quantile,
                genes_correlation_window,
                indices_of_markers,
                log_fraction_per_metacell_per_skeleton = view(
                    log_fraction_per_metacell_per_gene,
                    indices_of_neighborhood_metacells,
                    indices_of_skeletons,
                ),
                log_fraction_per_metacell_per_marker = view(
                    log_fraction_per_metacell_per_gene,
                    indices_of_neighborhood_metacells,
                    indices_of_markers,
                ),
                is_correlated_with_skeleton_per_gene = is_correlated_with_skeleton_in_neighborhood_per_gene,
                correlation_per_skeleton_per_marker,
                max_correlation_per_marker = tmp_per_marker,
                zero_correlation_buffers,
                scratch_per_marker,
                scratch_marker_window,
            )

            return nothing
        end

        set_matrix!(
            daf,
            "gene",
            "block",
            "is_correlated_with_skeleton_in_neighborhood",
            bestify(is_correlated_with_skeleton_in_neighborhood_per_gene_per_block);
            overwrite,
        )

        @debug (
            "Mean markers correlated with skeleton in neighborhood: " *
            "$(sum(is_correlated_with_skeleton_in_neighborhood_per_gene_per_block) / n_blocks)"
        ) _group = :mcs_results
    end

    return nothing
end

"""
    compute_matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block!(
        daf::DafWriter;
        min_gene_correlation::AbstractFloat = function_default(
            compute_vector_of_is_correlated_with_skeleton_per_gene!,
            :min_gene_correlation,
        ),
        min_gene_correlation_quantile::AbstractFloat = function_default(
            compute_vector_of_is_correlated_with_skeleton_per_gene!,
            :min_gene_correlation_quantile,
        ),
        genes_correlation_window::Integer = function_default(
            compute_vector_of_is_correlated_with_skeleton_per_gene!,
            :genes_correlation_window,
        ),
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block`](@ref). This just invokes
[`compute_vector_of_is_correlated_with_skeleton_per_gene!`](@ref) for the metacells in each environment.
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_skeleton_per_gene(RequiredInput),
        vector_of_n_environment_metacells_per_block(RequiredInput),
        matrix_of_is_in_environment_per_metacell_per_block(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block(CreatedOutput),
    ],
) function compute_matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block!(
    daf::DafWriter;
    min_gene_correlation::AbstractFloat = function_default(
        compute_vector_of_is_correlated_with_skeleton_per_gene!,
        :min_gene_correlation,
    ),
    min_gene_correlation_quantile::AbstractFloat = function_default(
        compute_vector_of_is_correlated_with_skeleton_per_gene!,
        :min_gene_correlation_quantile,
    ),
    genes_correlation_window::Integer = function_default(
        compute_vector_of_is_correlated_with_skeleton_per_gene!,
        :genes_correlation_window,
    ),
    overwrite::Bool = false,
)::Nothing
    n_genes = axis_length(daf, "gene")
    n_blocks = axis_length(daf, "block")
    n_metacells = axis_length(daf, "metacell")

    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_is_skeleton_per_gene = get_vector(daf, "gene", "is_skeleton")
    stored_log_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "log_linear_fraction")
    stored_is_in_environment_per_metacell_per_block = get_matrix(daf, "metacell", "block", "is_in_environment")
    stored_n_environment_metacells_per_block = get_vector(daf, "block", "n_environment_metacells")

    @barrier daf::DafWriter begin
        indices_of_markers = findall(plain_array(stored_is_marker_per_gene))
        n_markers = length(indices_of_markers)

        indices_of_skeletons = findall(plain_array(stored_is_skeleton_per_gene))
        n_skeletons = length(indices_of_skeletons)

        log_fraction_per_metacell_per_gene = plain_array(stored_log_fraction_per_metacell_per_gene)

        is_in_environment_per_metacell_per_block = plain_array(stored_is_in_environment_per_metacell_per_block)

        is_correlated_with_skeleton_in_environment_per_gene_per_block = zeros(Bool, n_genes, n_blocks)

        n_environment_metacells_per_block = plain_array(stored_n_environment_metacells_per_block)
        max_n_environment_metacells = maximum(n_environment_metacells_per_block)

        is_in_environment_per_metacell_per_worker =
            BitVector[BitVector(undef, n_metacells) for _ in 1:max_worker_id(n_blocks)]
        tmp_per_marker_per_worker = Matrix{Float32}(undef, n_markers, max_worker_id(n_blocks))
        correlation_per_skeleton_per_marker_per_worker =
            Matrix{Float32}[Matrix{Float32}(undef, n_skeletons, n_markers) for _ in 1:max_worker_id(n_blocks)]
        zero_correlation_buffers_per_worker = ZeroCorrelationBuffers[
            ZeroCorrelationBuffers(;
                n_rows = max_n_environment_metacells,
                n_left_columns = n_skeletons,
                n_right_columns = n_markers,
            ) for _ in 1:max_worker_id(n_blocks)
        ]
        scratch_per_marker_per_worker =
            Vector{Float32}[Vector{Float32}(undef, n_markers) for _ in 1:max_worker_id(n_blocks)]
        scratch_markers_window_per_worker =
            Vector{Float32}[Vector{Float32}(undef, genes_correlation_window) for _ in 1:max_worker_id(n_blocks)]

        indices_of_environment_metacells_per_worker =
            Vector{Int}[Vector{Int}(undef, max_n_environment_metacells) for _ in 1:max_worker_id(n_blocks)]

        parallel_loop_wo_rng(
            1:n_blocks;
            weights = n_environment_metacells_per_block,
            progress = DebugProgress(
                sum(n_environment_metacells_per_block);
                group = :mcs_loops,
                desc = "is_correlated_with_skeleton_in_environment_per_gene_per_block",
            ),
        ) do block_index
            worker_id = current_worker_id(block_index, n_blocks)
            @views tmp_per_marker = tmp_per_marker_per_worker[:, worker_id]
            correlation_per_skeleton_per_marker = correlation_per_skeleton_per_marker_per_worker[worker_id]
            zero_correlation_buffers = zero_correlation_buffers_per_worker[worker_id]
            scratch_per_marker = scratch_per_marker_per_worker[worker_id]
            scratch_marker_window = scratch_markers_window_per_worker[worker_id]

            is_in_environment_per_metacell = is_in_environment_per_metacell_per_worker[worker_id]
            @views is_in_environment_per_metacell .= is_in_environment_per_metacell_per_block[:, block_index]

            indices_of_max_environment_metacells = indices_of_environment_metacells_per_worker[worker_id]
            n_environment_metacells = 0
            @foreach_true_index is_in_environment_per_metacell metacell_index begin
                n_environment_metacells += 1
                indices_of_max_environment_metacells[n_environment_metacells] = metacell_index
            end
            @assert n_environment_metacells == n_environment_metacells_per_block[block_index]
            @views indices_of_environment_metacells = indices_of_max_environment_metacells[1:n_environment_metacells]

            @views is_correlated_with_skeleton_in_environment_per_gene =
                is_correlated_with_skeleton_in_environment_per_gene_per_block[:, block_index]

            fill_vector_of_is_correlated_with_skeleton_per_gene!(;
                min_gene_correlation,
                min_gene_correlation_quantile,
                genes_correlation_window,
                indices_of_markers,
                log_fraction_per_metacell_per_skeleton = view(
                    log_fraction_per_metacell_per_gene,
                    indices_of_environment_metacells,
                    indices_of_skeletons,
                ),
                log_fraction_per_metacell_per_marker = view(
                    log_fraction_per_metacell_per_gene,
                    indices_of_environment_metacells,
                    indices_of_markers,
                ),
                is_correlated_with_skeleton_per_gene = is_correlated_with_skeleton_in_environment_per_gene,
                correlation_per_skeleton_per_marker,
                max_correlation_per_marker = tmp_per_marker,
                zero_correlation_buffers,
                scratch_per_marker,
                scratch_marker_window,
            )

            return nothing
        end

        set_matrix!(
            daf,
            "gene",
            "block",
            "is_correlated_with_skeleton_in_environment",
            bestify(is_correlated_with_skeleton_in_environment_per_gene_per_block);
            overwrite,
        )

        @debug (
            "Mean markers correlated with skeleton in environment: " *
            "$(sum(is_correlated_with_skeleton_in_environment_per_gene_per_block) / n_blocks)"
        ) _group = :mcs_results
    end

    return nothing
end

"""
    compute_matrix_of_correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block!(
        daf::DafWriter;
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool,
    )::Nothing

Compute and set [`matrix_of_correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [
        block_axis(RequiredInput),
        metacell_axis(RequiredInput),
        cell_axis(RequiredInput),
        gene_axis(RequiredInput),
    ],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_n_neighborhood_cells_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block(CreatedOutput),
        vector_of_is_lateral_per_gene(RequiredInput),
        matrix_of_is_neighborhood_marker_per_gene_per_block(RequiredInput),
    ],
) function compute_matrix_of_correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block!(  # NOT COMPILED
    daf::DafWriter;
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    n_genes = axis_length(daf, "gene")
    n_blocks = axis_length(daf, "block")

    stored_is_lateral_per_gene = get_vector(daf, "gene", "is_lateral")
    stored_is_neighborhood_marker_per_gene_per_block = get_matrix(daf, "gene", "block", "is_neighborhood_marker")
    # Only marker genes are correlated (the neighborhood-marker means use a subset); zero for non-marker genes.
    stored_indices_of_included_genes = get_query(daf, "@ gene [ is_marker ] : index")
    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    stored_UMIs_per_gene_per_metacell = get_matrix(daf, "gene", "metacell", "UMIs")
    stored_total_UMIs_per_cell = get_vector(daf, "cell", "total_UMIs")
    stored_total_UMIs_per_metacell = get_vector(daf, "metacell", "total_UMIs")
    stored_metacell_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : index")
    stored_block_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : block : index")
    stored_is_in_neighborhood_per_other_block_per_base_block = get_matrix(daf, "block", "block", "is_in_neighborhood")

    @barrier daf::DafWriter begin
        is_lateral_per_gene = plain_array(stored_is_lateral_per_gene)
        is_neighborhood_marker_per_gene_per_block = plain_array(stored_is_neighborhood_marker_per_gene_per_block)
        indices_of_included_genes = stored_indices_of_included_genes.array

        UMIs_per_gene_per_cell = stored_UMIs_per_gene_per_cell.array
        require_sparse_matrix(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)
        UMIs_per_gene_per_metacell = stored_UMIs_per_gene_per_metacell.array

        total_UMIs_per_cell = plain_array(stored_total_UMIs_per_cell)
        total_UMIs_per_metacell = plain_array(stored_total_UMIs_per_metacell)

        metacell_index_per_cell = stored_metacell_index_per_cell.array
        block_index_per_cell = stored_block_index_per_cell.array

        is_in_neighborhood_per_other_block_per_base_block =
            plain_array(stored_is_in_neighborhood_per_other_block_per_base_block)

        correlation_per_gene_per_block = zeros(Float32, n_genes, n_blocks)

        # Punctuated: leave-one-out makes each cell's metacell log fraction vary per cell. Each cell's `x`, `y` are
        # per-(cell, gene) and each block's neighborhood is a union of whole blocks, so accumulate the Pearson
        # sufficient statistics per block once and combine each target's neighborhood blocks (exact, far cheaper than
        # the dense gather).
        own_block_index_per_cell = own_block_indices(block_index_per_cell, metacell_index_per_cell)
        own_block_punctuated_correlation_per_gene_per_block!(
            correlation_per_gene_per_block,
            own_block_index_per_cell,
            is_in_neighborhood_per_other_block_per_base_block,
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell,
            metacell_index_per_cell,
            UMIs_per_gene_per_metacell,
            total_UMIs_per_metacell,
            indices_of_included_genes,
            gene_fraction_regularization;
            name = "correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block",
        )

        # Each block's mean correlation over its non-lateral neighborhood marker genes.
        mean_correlation_per_block = Vector{Float32}(undef, n_blocks)
        is_neighborhood_pertinent_marker_per_gene = BitVector(undef, n_genes)
        for block_index in 1:n_blocks
            @views is_neighborhood_marker_per_gene = is_neighborhood_marker_per_gene_per_block[:, block_index]
            @. is_neighborhood_pertinent_marker_per_gene = is_neighborhood_marker_per_gene & !is_lateral_per_gene
            mean_correlation_per_block[block_index] =
                mean(correlation_per_gene_per_block[is_neighborhood_pertinent_marker_per_gene, block_index])
        end

        set_matrix!(
            daf,
            "gene",
            "block",
            "correlation_between_neighborhood_cells_and_punctuated_metacells",
            bestify(correlation_per_gene_per_block);
            overwrite,
        )

        @debug (
            "Mean correlation of neighborhood pertinent marker genes between neighborhood cells and their punctuated" *
            " metacells: " *
            "$(mean(mean_correlation_per_block))"
        ) _group = :mcs_results
    end
    return nothing
end

# The base block of each of the other repository's cells, for
# `correlation_between_base_neighborhood_cells_and_metacells_per_gene_per_base_block`. Returns `nothing` when the two
# repositories share the cell axis (the kernel then reads the base blocks positionally, which is cheaper); otherwise
# maps each of the other repository's cells to its base block by name (the other cells being a subset of the base
# cells).
Base.@nospecializeinfer function base_block_index_per_other_cell(;
    @nospecialize(base_daf::DafReader),
    @nospecialize(other_daf::DafReader),
)::Maybe{Vector{<:Integer}}
    if is_same_axis(; first_daf = base_daf, second_daf = other_daf, first_axis = "cell")
        return nothing
    end
    stored_base_block_index_per_base_cell = get_query(base_daf, "@ cell : metacell ?? 0 : block : index")  # UNTESTED
    base_cell_index_per_other_cell = axis_indices(base_daf, "cell", axis_vector(other_daf, "cell"))  # UNTESTED
    return @barrier begin  # UNTESTED
        stored_base_block_index_per_base_cell.array[base_cell_index_per_other_cell]  # NOT COMPILED
    end
end

# The block of each cell which has a metacell, and zero for the cells which don't.
function own_block_indices(
    block_index_per_cell::AbstractVector{T},
    metacell_index_per_cell::AbstractVector{<:Integer},
)::Vector{T} where {T <: Integer}
    return T[
        metacell_index > 0 ? block_index : zero(T) for
        (metacell_index, block_index) in zip(metacell_index_per_cell, block_index_per_cell)
    ]
end

# The shared kernel behind the punctuated and projected base-neighborhood correlations. For each base block, over the
# cells of its neighborhood that have a metacell (`metacell_index_per_cell > 0`), correlate each included gene's log
# linear fraction in the cell against its log linear fraction in the cell's metacell. When `punctuate`, the metacell
# excludes the correlated cell's own UMIs (used when the cell is a member of the metacell); otherwise the full metacell
# is used (for held-out cells projected onto a metacell they were never part of). `is_punctuated_per_cell`, when given,
# selects leave-one-out per cell (members of their projected metacell are punctuated, the rest are not). The cells,
# their metacells, and the metacell expression are supplied by the caller (they come from different repositories in the
# two uses); the blocks, neighborhoods and gene axis come from `base_daf`. Returns the per-gene-per-base-block
# correlation matrix and the number of participating neighborhood cells per base block (for the caller to discard blocks
# with too few cells to correlate).
Base.@nospecializeinfer function correlation_between_base_neighborhood_cells_and_metacells_per_gene_per_base_block(;
    @nospecialize(base_daf::DafReader),
    metacell_index_per_cell::AbstractVector{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    UMIs_per_gene_per_metacell::AbstractMatrix{<:Integer},
    punctuate::Bool,
    gene_fraction_regularization::AbstractFloat,
    base_block_index_per_cell::Maybe{AbstractVector{<:Integer}} = nothing,
    is_punctuated_per_cell::Maybe{Union{AbstractVector{Bool}, BitVector}} = nothing,
)::Tuple{Matrix{Float32}, Vector{Int}}
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    n_base_blocks = axis_length(base_daf, "block")
    n_genes = axis_length(base_daf, "gene")

    # Only marker genes are correlated: every consumer of the result (the pertinent-marker means) uses a subset of the
    # markers, so correlating non-marker genes is wasted work. This is zero for non-marker genes.
    stored_indices_of_included_genes = get_query(base_daf, "@ gene [ is_marker ] : index")
    stored_is_in_neighborhood_per_other_block_per_base_block =
        get_matrix(base_daf, "block", "block", "is_in_neighborhood")

    # Without an explicit mapping, the cells share the base repository's cell axis and each cell's base block is read
    # positionally. Otherwise the caller supplies each cell's base block (via a name join, when the cells are a subset
    # of the base repository - cross validation on held-out cells).
    stored_base_block_index_per_cell = if base_block_index_per_cell === nothing
        get_query(base_daf, "@ cell : metacell ?? 0 : block : index")
    else
        base_block_index_per_cell  # UNTESTED
    end

    return (@barrier begin
        indices_of_included_genes = stored_indices_of_included_genes.array
        is_in_neighborhood_per_other_block_per_base_block =
            plain_array(stored_is_in_neighborhood_per_other_block_per_base_block)
        base_block_index_per_cell = plain_array(stored_base_block_index_per_cell)
        n_cells = length(base_block_index_per_cell)
        @assert length(metacell_index_per_cell) == n_cells
        @assert length(total_UMIs_per_cell) == n_cells

        # Each base block's neighborhood is a union of whole base blocks, so both kernels accumulate the Pearson
        # sufficient statistics per base block once, and combine each base block's neighborhood base blocks.
        own_block_index_per_cell =
            own_block_indices(base_block_index_per_cell, metacell_index_per_cell)
        correlation_per_gene_per_base_block =
            zeros(Float32, n_genes, n_base_blocks)
        if !punctuate && is_punctuated_per_cell === nothing
            # Projected metacells are never the cell's own (no leave-one-out), so each metacell's log fraction of a gene
            # is the same for all its cells.
            own_block_reference_correlation_per_gene_per_block!(
                correlation_per_gene_per_base_block,
                own_block_index_per_cell,
                is_in_neighborhood_per_other_block_per_base_block,
                UMIs_per_gene_per_cell,
                total_UMIs_per_cell,
                metacell_index_per_cell,
                UMIs_per_gene_per_metacell,
                total_UMIs_per_metacell,
                indices_of_included_genes,
                indices_of_included_genes,
                gene_fraction_regularization;
                name = "correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block",
            )
        else
            # With `is_punctuated_per_cell`, leave-one-out is applied only to the flagged cells (members of their
            # projected metacell); the rest use the full metacell.
            own_block_punctuated_correlation_per_gene_per_block!(
                correlation_per_gene_per_base_block,
                own_block_index_per_cell,
                is_in_neighborhood_per_other_block_per_base_block,
                UMIs_per_gene_per_cell,
                total_UMIs_per_cell,
                metacell_index_per_cell,
                UMIs_per_gene_per_metacell,
                total_UMIs_per_metacell,
                indices_of_included_genes,
                gene_fraction_regularization;
                is_punctuated_per_cell,
                name = "correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block",
            )
        end

        # Each base block's participating cell count, combined over its neighborhood base blocks (gene independent).
        n_participating_cells_per_base_block =
            n_neighborhood_cells_per_target_block(
                own_block_index_per_cell,
                is_in_neighborhood_per_other_block_per_base_block,
            )

        (
            correlation_per_gene_per_base_block,
            n_participating_cells_per_base_block,
        )
    end)::Tuple{Matrix{Float32}, Vector{Int}}
end

# Log the mean base-neighborhood correlation over each base block's pertinent marker genes (neighborhood marker and not
# lateral), averaged over the base blocks that had at least two participating cells. `is_in_bin_per_gene === nothing`
# logs a single mean; otherwise it logs the in-bin and out-of-bin means separately (the cross-validation split). The
# `metacells_qualifier` ("punctuated" or "projected") distinguishes the two correlation kinds in the log text, which the
# summary scripts grep.
Base.@nospecializeinfer function log_base_neighborhood_correlation_means(;
    @nospecialize(base_daf::DafReader),
    correlation_per_gene_per_base_block::AbstractMatrix{<:AbstractFloat},
    n_participating_cells_per_base_block::AbstractVector{<:Integer},
    is_in_bin_per_gene::Maybe{Union{AbstractVector{Bool}, BitVector}},
    metacells_qualifier::AbstractString,
)::Nothing
    stored_is_lateral_per_gene = get_vector(base_daf, "gene", "is_lateral")
    stored_is_base_neighborhood_marker_per_gene_per_base_block =
        get_matrix(base_daf, "gene", "block", "is_neighborhood_marker")

    @barrier begin
        is_pertinent_per_gene = Vector{Bool}(.!densify(stored_is_lateral_per_gene.array))

        function mean_over_relevant(is_relevant_per_gene::AbstractVector{Bool})::Vector{Float32}
            return mean_relevant_correlation_per_participating_base_block(;
                correlation_per_gene_per_base_block,
                n_participating_cells_per_base_block,
                is_marker_per_gene_per_base_block = stored_is_base_neighborhood_marker_per_gene_per_base_block,
                is_relevant_per_gene,
            )
        end

        function log_mean(mean_per_base_block::AbstractVector{<:AbstractFloat})::Float64
            valid_mean_per_base_block = filter(!isnan, mean_per_base_block)  # UNTESTED
            return isempty(valid_mean_per_base_block) ? NaN : mean(Float64, valid_mean_per_base_block)  # UNTESTED
        end

        if is_in_bin_per_gene === nothing
            all_mean_per_base_block = mean_over_relevant(is_pertinent_per_gene)
            @debug (
                "Mean correlation of base neighborhood pertinent marker genes between base neighborhood cells and " *
                "their $(metacells_qualifier) metacells: $(log_mean(all_mean_per_base_block))"
            ) _group = :mcs_results
        else
            in_bin_mean_per_base_block = mean_over_relevant(is_pertinent_per_gene .& is_in_bin_per_gene)  # UNTESTED
            out_bin_mean_per_base_block = mean_over_relevant(is_pertinent_per_gene .& .!is_in_bin_per_gene)  # UNTESTED
            @debug (  # UNTESTED
                "Mean correlation of base neighborhood bin pertinent marker genes between base neighborhood cells " *
                "and their $(metacells_qualifier) metacells: $(log_mean(in_bin_mean_per_base_block))"
            ) _group = :mcs_results
            @debug (  # UNTESTED
                "Mean correlation of base neighborhood !bin pertinent marker genes between base neighborhood cells " *
                "and their $(metacells_qualifier) metacells: $(log_mean(out_bin_mean_per_base_block))"
            ) _group = :mcs_results
        end
    end
    return nothing
end

# The mean correlation per base block of its markers which are relevant. A base block with fewer than two participating
# cells, or with no such genes, is `NaN`.
function mean_relevant_correlation_per_participating_base_block(;
    correlation_per_gene_per_base_block::AbstractMatrix{<:AbstractFloat},
    n_participating_cells_per_base_block::AbstractVector{<:Integer},
    is_marker_per_gene_per_base_block::AbstractMatrix{Bool},
    is_relevant_per_gene::AbstractVector{Bool},
)::Vector{Float32}
    n_genes, n_base_blocks = size(correlation_per_gene_per_base_block)
    is_marker_per_gene = Vector{Bool}(undef, n_genes)
    mean_per_base_block = fill(NaN32, n_base_blocks)
    indices_of_participating_base_blocks = findall(>=(2), n_participating_cells_per_base_block)
    with_column_reader_per_worker(
        is_marker_per_gene_per_base_block;
        n_positions = 1,
        columns = indices_of_participating_base_blocks,
    ) do marker_reader_per_worker
        marker_reader = only(marker_reader_per_worker)
        for base_block_index in indices_of_participating_base_blocks
            fill_dense_column!(is_marker_per_gene, read_column(marker_reader, base_block_index))
            sum_correlation = 0.0
            n_relevant_genes = 0
            @inbounds for gene_index in 1:n_genes
                if is_marker_per_gene[gene_index] && is_relevant_per_gene[gene_index]
                    sum_correlation += correlation_per_gene_per_base_block[gene_index, base_block_index]
                    n_relevant_genes += 1
                end
            end
            if n_relevant_genes > 0
                mean_per_base_block[base_block_index] = Float32(sum_correlation / n_relevant_genes)
            end
        end
        return nothing
    end
    return mean_per_base_block
end

"""
    compute_matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block!(;
        other_daf::DafWriter,
        base_daf::DafReader,
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set
[`matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block`](@ref). This
will also copy [`base_block_axis`](@ref) from the `base_daf` into the `other_daf` if needed.

# Other

$(CONTRACT1)

# Base

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(
    name = "other_daf",
    axes = [
        gene_axis(RequiredInput),
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        base_block_axis(GuaranteedOutput),
    ],
    data = [
        # The gene masks are read from `base_daf`; the other repository's may differ (e.g. it excludes the held-out
        # cross-validation gene bin) and are not consulted here.
        vector_of_is_excluded_per_gene(OptionalInput),
        vector_of_is_lateral_per_gene(OptionalInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block(
            CreatedOutput,
        ),
    ],
) Contract(
    name = "base_daf",
    axes = [
        gene_axis(RequiredInput),
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
    ],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        matrix_of_is_neighborhood_marker_per_gene_per_block(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_n_neighborhood_cells_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
    ],
) function compute_matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block!(;
    other_daf::DafWriter,
    base_daf::DafReader,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    bin::Maybe{Integer} = nothing,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)

    @assert is_same_axis(; first_daf = base_daf, second_daf = other_daf, first_axis = "gene")

    if has_axis(other_daf, "base_block")
        @assert is_same_axis(;  # UNTESTED
            first_daf = other_daf,
            second_daf = base_daf,
            first_axis = "base_block",
            second_axis = "block",
        )
    else
        copy_axis!(source = base_daf, destination = other_daf, axis = "block", rename = "base_block"; overwrite)
    end

    # The other repository's cells may be a subset of the base repository's (cross validation scores a model built on a
    # subset of the cells). When the axes match, score positionally; otherwise map each cell to its base block by name.
    base_block_index_per_cell = base_block_index_per_other_cell(; base_daf, other_daf)

    stored_metacell_index_per_cell = get_query(other_daf, "@ cell : metacell ?? 0 : index")
    stored_total_UMIs_per_cell = get_vector(other_daf, "cell", "total_UMIs")
    stored_total_UMIs_per_metacell = get_vector(other_daf, "metacell", "total_UMIs")
    stored_UMIs_per_gene_per_cell = get_matrix(other_daf, "gene", "cell", "UMIs")
    stored_UMIs_per_gene_per_metacell = get_matrix(other_daf, "gene", "metacell", "UMIs")

    if bin === nothing
        stored_bin_per_gene = nothing
    else
        # The gene `bin` is a cross-validation property of the model (`other_daf`), not of the base repository, which
        # has no bins. It is not part of the contract, so read it from the unwrapped daf.
        daf = other_daf isa DataAxesFormats.Contracts.ContractDaf ? other_daf.daf : other_daf  # UNTESTED
        stored_bin_per_gene = get_vector(daf, "gene", "bin")  # UNTESTED
    end

    @barrier (base_daf::DafReader, other_daf::DafWriter) begin
        UMIs_per_gene_per_cell = stored_UMIs_per_gene_per_cell.array
        require_sparse_matrix(other_daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)

        correlation_per_gene_per_base_block, n_participating_cells_per_base_block =
            correlation_between_base_neighborhood_cells_and_metacells_per_gene_per_base_block(;
                base_daf,
                metacell_index_per_cell = stored_metacell_index_per_cell.array,
                total_UMIs_per_cell = plain_array(stored_total_UMIs_per_cell),
                UMIs_per_gene_per_cell,
                total_UMIs_per_metacell = plain_array(stored_total_UMIs_per_metacell),
                UMIs_per_gene_per_metacell = stored_UMIs_per_gene_per_metacell.array,
                punctuate = true,
                gene_fraction_regularization,
                base_block_index_per_cell,
            )

        set_matrix!(
            other_daf,
            "gene",
            "base_block",
            "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
            bestify(correlation_per_gene_per_base_block);
            overwrite,
        )

        if bin === nothing
            is_in_bin_per_gene = nothing
        else
            is_in_bin_per_gene = plain_array(stored_bin_per_gene) .== bin  # UNTESTED
            @assert any(is_in_bin_per_gene)  # UNTESTED
            @assert !all(is_in_bin_per_gene)  # UNTESTED
        end

        log_base_neighborhood_correlation_means(;
            base_daf,
            correlation_per_gene_per_base_block,
            n_participating_cells_per_base_block,
            is_in_bin_per_gene,
            metacells_qualifier = "punctuated",
        )
    end

    return nothing
end

"""
    compute_vector_of_mean_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_base_block!(;
        other_daf::DafWriter,
        base_daf::DafReader,
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set
[`vector_of_mean_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_base_block`](@ref) by reducing
[`matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block`](@ref) to one
number per base block.

The genes averaged over are the environment markers of the base block which are not lateral and whose correlation is
not zero. A zero is what a gene which took no part in the correlation is left at, and the environment markers are a
subset of the markers the correlation was computed for, so this is the mean over the genes the base block's environment
is told apart by. A base block with no such gene is zero, the way a correlation says it measured nothing.

# Other

$(CONTRACT1)

# Base

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(
    name = "other_daf",
    axes = [gene_axis(RequiredInput), base_block_axis(RequiredInput)],
    data = [
        matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block(
            RequiredInput,
        ),
        vector_of_mean_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_base_block(
            CreatedOutput,
        ),
    ],
) Contract(
    name = "base_daf",
    # The gene masks are read from `base_daf`, as they are for the correlation itself; the other repository's may
    # differ (e.g. it excludes the held-out cross-validation gene bin) and are not consulted here.
    axes = [gene_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_is_lateral_per_gene(RequiredInput),
        matrix_of_is_environment_marker_per_gene_per_block(RequiredInput),
    ],
) function compute_vector_of_mean_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_base_block!(;
    other_daf::DafWriter,
    base_daf::DafReader,
    overwrite::Bool = false,
)::Nothing
    @assert is_same_axis(; first_daf = base_daf, second_daf = other_daf, first_axis = "gene")
    @assert is_same_axis(;
        first_daf = base_daf,
        second_daf = other_daf,
        first_axis = "block",
        second_axis = "base_block",
    )

    n_base_blocks = axis_length(base_daf, "block")

    stored_is_lateral_per_gene = get_vector(base_daf, "gene", "is_lateral")
    stored_is_environment_marker_per_gene_per_base_block =
        get_matrix(base_daf, "gene", "block", "is_environment_marker")
    stored_correlation_per_gene_per_base_block = get_matrix(
        other_daf,
        "gene",
        "base_block",
        "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
    )

    # A base block with no gene to average over is left at zero, which is how a correlation says it measured nothing
    # here - the same way this vector's own matrix marks a gene which says nothing about a block.
    mean_correlation_per_base_block = zeros(Float32, n_base_blocks)
    @barrier begin
        fill_mean_relevant_correlation_per_base_block!(;
            mean_correlation_per_base_block,
            is_lateral_per_gene = plain_array(stored_is_lateral_per_gene),
            is_environment_marker_per_gene_per_base_block = stored_is_environment_marker_per_gene_per_base_block,
            correlation_per_gene_per_base_block = stored_correlation_per_gene_per_base_block,
        )
    end

    set_vector!(
        other_daf,
        "base_block",
        "mean_correlation_between_base_neighborhood_cells_and_punctuated_metacells",
        mean_correlation_per_base_block;
        overwrite,
    )

    valid_mean_per_base_block = filter(!=(0), mean_correlation_per_base_block)
    mean_correlation_over_base_blocks =
        isempty(valid_mean_per_base_block) ? 0 : mean(Float64, valid_mean_per_base_block)
    @debug (
        "Mean correlation of base neighborhood environment marker genes between base neighborhood cells and their " *
        "punctuated metacells: $(mean_correlation_over_base_blocks)"
    ) _group = :mcs_results
    return nothing
end

# The mean correlation per base block of its relevant genes: its environment markers which aren't lateral and have a
# nonzero correlation. Each base block's columns are read once, and its genes are summed in order, so the sums don't
# depend on the number of threads.
function fill_mean_relevant_correlation_per_base_block!(;
    mean_correlation_per_base_block::AbstractVector{Float32},
    is_lateral_per_gene::AbstractVector{Bool},
    is_environment_marker_per_gene_per_base_block::AbstractMatrix{Bool},
    correlation_per_gene_per_base_block::AbstractMatrix{C},
)::Nothing where {C <: AbstractFloat}
    n_genes, n_base_blocks = size(correlation_per_gene_per_base_block)
    n_workers = max_worker_id(n_base_blocks)
    correlation_per_gene_per_worker = undef_vectors_per_worker(C, n_genes, n_workers)
    is_environment_marker_per_gene_per_worker = undef_vectors_per_worker(Bool, n_genes, n_workers)

    with_column_reader_per_worker(
        is_environment_marker_per_gene_per_base_block;
        n_positions = n_base_blocks,
    ) do marker_reader_per_worker
        parallel_foreach_column_wo_rng(
            correlation_per_gene_per_base_block;
            name = "mean_relevant_correlation_per_base_block",
        ) do position, base_block_index, correlation_column
            worker_id = current_worker_id(position, n_base_blocks)
            correlation_per_gene = correlation_per_gene_per_worker[worker_id]
            is_environment_marker_per_gene = is_environment_marker_per_gene_per_worker[worker_id]
            fill_dense_column!(correlation_per_gene, correlation_column)
            fill_dense_column!(
                is_environment_marker_per_gene,
                read_column(marker_reader_per_worker[worker_id], base_block_index),
            )

            sum_correlation = 0.0
            n_relevant_genes = 0
            @inbounds for gene_index in 1:n_genes
                correlation = correlation_per_gene[gene_index]
                if correlation != 0 && is_environment_marker_per_gene[gene_index] && !is_lateral_per_gene[gene_index]
                    sum_correlation += correlation
                    n_relevant_genes += 1
                end
            end
            if n_relevant_genes > 0
                mean_correlation_per_base_block[base_block_index] = Float32(sum_correlation / n_relevant_genes)
            end
            return nothing
        end
        return nothing
    end
    return nothing
end

# Which of this repository's blocks hold each base block's neighborhood cells, and how many of them each holds. Held as
# a list per base block rather than as a matrix, since a base block's neighborhood reaches only a few of them.
struct BaseNeighborhoodCells
    block_indices_per_base_block::Vector{Vector{Int32}}
    n_cells_per_block_position_per_base_block::Vector{Vector{Int32}}
end

"""
    compute_module_sharing_at_changed_base_blocks!(;
        other_daf::DafWriter,
        base_daf::DafReader,
        min_changed_correlation::AbstractFloat = $(DEFAULT.min_changed_correlation),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set, for each gene, how often it is in no module and which regulators it shares one with, separately where
these metacells improved its correlation with the cells and where they degraded it - that is,
[`vector_of_mean_no_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_gene`](@ref),
[`matrix_of_mean_shared_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_regulator_per_gene`](@ref)
and their degraded counterparts. Where the correlations say which genes the sharpening moved, these say what it moved
them with.

A gene improved in a base block when its correlation there is at least `min_changed_correlation` above what it is in
the `base_daf`, and degraded when it is at least that far below; a base block whose base correlation is zero says
nothing about the gene and counts for neither. The cells of a base block are those of its neighborhood which have a
metacell here - the cells the correlation itself was measured over - and each is in one block of this repository, whose
modules say which module that block gives each gene.

The no-module fraction is out of all of a base block's cells, and the regulator fractions are out of only those whose
block does give the gene a module. Both are averaged over the base blocks of the side in question. A gene with no such
base block, or which is in no module in any of their cells, is left with a no-module fraction of one and a column of
zeros; read a column only where the no-module fraction is below one.

# Other

$(CONTRACT1)

# Base

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(
    name = "other_daf",
    axes = [
        gene_axis(RequiredInput),
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
        base_block_axis(RequiredInput),
    ],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_module_per_gene_per_block(RequiredInput),
        matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block(
            RequiredInput,
        ),
        vector_of_mean_no_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_gene(CreatedOutput),
        vector_of_mean_no_module_fraction_in_base_neighborhood_cells_at_degraded_base_blocks_per_gene(CreatedOutput),
        matrix_of_mean_shared_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_regulator_per_gene(
            CreatedOutput,
        ),
        matrix_of_mean_shared_module_fraction_in_base_neighborhood_cells_at_degraded_base_blocks_per_regulator_per_gene(
            CreatedOutput,
        ),
    ],
) Contract(
    name = "base_daf",
    # The gene masks and the neighborhoods are the base repository's, as they are for the correlation this reads.
    axes = [
        gene_axis(RequiredInput),
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
    ],
    data = [
        vector_of_is_regulator_per_gene(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block(
            RequiredInput,
        ),
    ],
) function compute_module_sharing_at_changed_base_blocks!(;  # NOT COMPILED
    other_daf::DafWriter,
    base_daf::DafReader,
    min_changed_correlation::AbstractFloat = 0.05,
    overwrite::Bool = false,
)::Nothing
    @assert min_changed_correlation > 0
    @assert is_same_axis(; first_daf = base_daf, second_daf = other_daf, first_axis = "gene")
    @assert is_same_axis(;
        first_daf = base_daf,
        second_daf = other_daf,
        first_axis = "block",
        second_axis = "base_block",
    )

    n_genes = axis_length(base_daf, "gene")
    stored_indices_of_regulator_genes = get_query(base_daf, "@ gene [ is_regulator ] : index")
    stored_base_correlation_per_base_block_per_gene = get_matrix(
        base_daf,
        "base_block",
        "gene",
        "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
    )
    stored_correlation_per_base_block_per_gene = get_matrix(
        other_daf,
        "base_block",
        "gene",
        "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
    )

    @barrier (base_daf::DafReader, other_daf::DafWriter) begin
        indices_of_regulator_genes = stored_indices_of_regulator_genes.array
        n_regulators = length(indices_of_regulator_genes)
        regulator_position_per_gene = zeros(Int32, n_genes)
        regulator_position_per_gene[indices_of_regulator_genes] = 1:n_regulators

        module_index_per_block_per_gene, regulator_positions_per_module_per_block =
            block_module_members(other_daf, regulator_position_per_gene)
        cells_of_base_blocks = base_neighborhood_cells_of_base_blocks(; base_daf, other_daf)

        # Everything here holds the genes in its columns, since the loop below walks the base blocks, the blocks and the
        # regulators of one gene at a time, and a column of them is contiguous where a row of them is a stride apart.

        # A gene is written only by the loop iteration which owns it, so the results are shared between the threads
        # rather than accumulated per thread and merged - which at this many threads would cost gigabytes of buffers.
        mean_no_module_fraction_per_side_per_gene = ones(Float32, 2, n_genes)
        mean_shared_fraction_per_regulator_per_gene_per_side =
            [zeros(Float32, n_regulators, n_genes), zeros(Float32, n_regulators, n_genes)]

        n_base_blocks = axis_length(other_daf, "base_block")
        n_workers = max_worker_id(n_genes)
        base_correlation_per_base_block_per_worker = undef_vectors_per_worker(Float32, n_base_blocks, n_workers)
        correlation_per_base_block_per_worker = undef_vectors_per_worker(Float32, n_base_blocks, n_workers)
        n_base_blocks_per_side_per_worker = undef_vectors_per_worker(Int, 2, n_workers)
        n_modular_base_blocks_per_side_per_worker = undef_vectors_per_worker(Int, 2, n_workers)
        no_module_fraction_sum_per_side_per_worker = undef_vectors_per_worker(Float64, 2, n_workers)
        shared_fraction_sum_per_regulator_per_side_per_worker =
            Matrix{Float64}[Matrix{Float64}(undef, n_regulators, 2) for _ in 1:n_workers]

        with_column_reader_per_worker(
            stored_base_correlation_per_base_block_per_gene;
            n_positions = n_genes,
        ) do base_correlation_reader_per_worker
            with_column_reader_per_worker(
                stored_correlation_per_base_block_per_gene;
                n_positions = n_genes,
            ) do correlation_reader_per_worker
                parallel_loop_wo_rng(
                    1:n_genes;
                    progress = DebugProgress(
                        n_genes;
                        group = :mcs_loops,
                        desc = "module_sharing_at_changed_base_blocks",
                    ),
                ) do gene_index
                    worker_id = current_worker_id(gene_index, n_genes)
                    base_correlation_per_base_block = base_correlation_per_base_block_per_worker[worker_id]
                    correlation_per_base_block = correlation_per_base_block_per_worker[worker_id]
                    shared_fraction_sum_per_regulator_per_side =
                        shared_fraction_sum_per_regulator_per_side_per_worker[worker_id]
                    fill_dense_column!(
                        base_correlation_per_base_block,
                        read_column(base_correlation_reader_per_worker[worker_id], gene_index),
                    )
                    fill_dense_column!(
                        correlation_per_base_block,
                        read_column(correlation_reader_per_worker[worker_id], gene_index),
                    )
                    collect_gene_module_sharing!(;
                        gene_index,
                        mean_no_module_fraction_per_side_per_gene,
                        mean_shared_fraction_per_regulator_per_gene_per_side,
                        base_correlation_per_base_block,
                        correlation_per_base_block,
                        n_base_blocks_per_side = n_base_blocks_per_side_per_worker[worker_id],
                        n_modular_base_blocks_per_side = n_modular_base_blocks_per_side_per_worker[worker_id],
                        no_module_fraction_sum_per_side = no_module_fraction_sum_per_side_per_worker[worker_id],
                        shared_fraction_sum_per_regulator_per_side,
                        min_changed_correlation,
                        cells_of_base_blocks,
                        module_index_per_block_per_gene,
                        regulator_positions_per_module_per_block,
                    )
                    return nothing
                end
                return nothing
            end
            return nothing
        end

        for (side_index, side) in enumerate(("improved", "degraded"))
            @views mean_no_module_fraction_per_gene = mean_no_module_fraction_per_side_per_gene[side_index, :]
            set_vector!(
                other_daf,
                "gene",
                "mean_no_module_fraction_in_base_neighborhood_cells_at_$(side)_base_blocks",
                Vector(mean_no_module_fraction_per_gene);
                overwrite,
            )
            set_matrix!(
                other_daf,
                "gene",
                "gene",
                "mean_shared_module_fraction_in_base_neighborhood_cells_at_$(side)_base_blocks",
                sparse_shared_fractions(
                    mean_shared_fraction_per_regulator_per_gene_per_side[side_index],
                    indices_of_regulator_genes,
                );
                overwrite,
            )
            @debug "Genes in a module where $(side): $(sum(mean_no_module_fraction_per_gene .< 1))" _group =
                :mcs_results
        end
    end

    return nothing
end

# Everything one gene takes from the base blocks it changed in. Each iteration writes only this gene's column of each
# result, so the loop over the genes is the one which parallelizes.
function collect_gene_module_sharing!(;
    gene_index::Integer,
    mean_no_module_fraction_per_side_per_gene::Matrix{Float32},
    mean_shared_fraction_per_regulator_per_gene_per_side::Vector{Matrix{Float32}},
    base_correlation_per_base_block::AbstractVector{<:AbstractFloat},
    correlation_per_base_block::AbstractVector{<:AbstractFloat},
    n_base_blocks_per_side::AbstractVector{<:Integer},
    n_modular_base_blocks_per_side::AbstractVector{<:Integer},
    no_module_fraction_sum_per_side::AbstractVector{Float64},
    shared_fraction_sum_per_regulator_per_side::AbstractMatrix{Float64},
    min_changed_correlation::AbstractFloat,
    cells_of_base_blocks::BaseNeighborhoodCells,
    module_index_per_block_per_gene::Matrix{Int32},
    regulator_positions_per_module_per_block::Vector{Vector{Vector{Int32}}},
)::Nothing
    n_base_blocks = length(base_correlation_per_base_block)
    fill!(n_base_blocks_per_side, 0)
    fill!(n_modular_base_blocks_per_side, 0)
    fill!(no_module_fraction_sum_per_side, 0)
    fill!(shared_fraction_sum_per_regulator_per_side, 0)

    @views module_index_per_block = module_index_per_block_per_gene[:, gene_index]

    for base_block_index in 1:n_base_blocks
        base_correlation = base_correlation_per_base_block[base_block_index]
        if base_correlation == 0
            continue
        end

        change = correlation_per_base_block[base_block_index] - base_correlation
        if change >= min_changed_correlation
            side_index = 1
        elseif change <= -min_changed_correlation
            side_index = 2
        else
            continue
        end

        block_indices = cells_of_base_blocks.block_indices_per_base_block[base_block_index]
        n_cells_per_block_position = cells_of_base_blocks.n_cells_per_block_position_per_base_block[base_block_index]
        n_base_block_cells = sum(n_cells_per_block_position)
        if n_base_block_cells == 0
            continue
        end

        modular_cells = 0
        for (block_index, n_cells) in zip(block_indices, n_cells_per_block_position)
            if module_index_per_block[block_index] > 0
                modular_cells += n_cells
            end
        end

        n_base_blocks_per_side[side_index] += 1
        no_module_fraction_sum_per_side[side_index] += (n_base_block_cells - modular_cells) / n_base_block_cells
        if modular_cells == 0
            continue
        end
        n_modular_base_blocks_per_side[side_index] += 1

        @views shared_fraction_sum_per_regulator = shared_fraction_sum_per_regulator_per_side[:, side_index]
        for (block_index, n_cells) in zip(block_indices, n_cells_per_block_position)
            module_index = module_index_per_block[block_index]
            if module_index > 0
                regulator_positions = regulator_positions_per_module_per_block[block_index][module_index]
                shared_fraction_sum_per_regulator[regulator_positions] .+= n_cells / modular_cells
            end
        end
    end

    for side_index in 1:2
        if n_base_blocks_per_side[side_index] > 0
            mean_no_module_fraction_per_side_per_gene[side_index, gene_index] =
                no_module_fraction_sum_per_side[side_index] / n_base_blocks_per_side[side_index]
        end
        if n_modular_base_blocks_per_side[side_index] > 0
            @views mean_shared_fraction_per_regulator_per_gene_per_side[side_index][:, gene_index] .=
                shared_fraction_sum_per_regulator_per_side[:, side_index] ./ n_modular_base_blocks_per_side[side_index]
        end
    end

    return nothing
end

# A cell counts when it has a metacell in both repositories, and it counts for every base block whose neighborhood
# holds the base block the cell is in - so the neighborhoods overlapping means a cell counts for several of them, as it
# does for the correlation these numbers accompany.
Base.@nospecializeinfer function base_neighborhood_cells_of_base_blocks(;  # NOT COMPILED
    @nospecialize(base_daf::DafReader),
    @nospecialize(other_daf::DafReader),
)::BaseNeighborhoodCells
    n_blocks = axis_length(other_daf, "block")
    n_base_blocks = axis_length(base_daf, "block")

    stored_base_block_index_per_cell = get_query(base_daf, "@ cell : metacell ?? 0 : block : index")
    stored_block_index_per_cell = get_query(other_daf, "@ cell : metacell ?? 0 : block : index")
    stored_is_in_neighborhood_per_own_base_block_per_base_block =
        get_matrix(base_daf, "block", "block", "is_in_neighborhood")

    n_cells_per_block_per_own_base_block = zeros(Int32, n_blocks, n_base_blocks)
    block_indices_per_base_block = Vector{Vector{Int32}}(undef, n_base_blocks)
    n_cells_per_block_position_per_base_block = Vector{Vector{Int32}}(undef, n_base_blocks)

    @barrier begin
        for (base_block_index, block_index) in
            zip(stored_base_block_index_per_cell.array, stored_block_index_per_cell.array)
            if base_block_index > 0 && block_index > 0
                n_cells_per_block_per_own_base_block[block_index, base_block_index] += 1
            end
        end

        n_cells_per_block_per_base_block =
            n_cells_per_block_per_own_base_block *
            plain_array(stored_is_in_neighborhood_per_own_base_block_per_base_block)

        for base_block_index in 1:n_base_blocks
            @views n_cells_per_block = n_cells_per_block_per_base_block[:, base_block_index]
            block_indices = Int32.(findall(n_cells_per_block .> 0))
            block_indices_per_base_block[base_block_index] = block_indices
            n_cells_per_block_position_per_base_block[base_block_index] = Int32.(n_cells_per_block[block_indices])
        end
    end

    return BaseNeighborhoodCells(block_indices_per_base_block, n_cells_per_block_position_per_base_block)
end

# The module each gene is in in each block, as an index into that block's modules (zero for a gene in no module), and
# the regulators of each of those modules, by their position among the regulator genes.
Base.@nospecializeinfer function block_module_members(  # NOT COMPILED
    @nospecialize(other_daf::DafReader),
    regulator_position_per_gene::AbstractVector{<:Integer},
)::Tuple{Matrix{Int32}, Vector{Vector{Vector{Int32}}}}
    stored_module_per_gene_per_block = get_matrix(other_daf, "gene", "block", "module")
    n_genes = axis_length(other_daf, "gene")
    n_blocks = axis_length(other_daf, "block")

    module_index_per_block_per_gene = zeros(Int32, n_blocks, n_genes)
    module_index_per_module_name_per_block =
        Dict{AbstractString, Int32}[Dict{AbstractString, Int32}() for _ in 1:n_blocks]
    regulator_positions_per_module_per_block = Vector{Vector{Int32}}[Vector{Vector{Int32}}() for _ in 1:n_blocks]

    @barrier begin
        with_column_reader_per_worker(
            stored_module_per_gene_per_block;
            policy = :serial,
            n_positions = n_blocks,
        ) do module_reader_per_worker
            module_reader = first(module_reader_per_worker)
            for block_index in 1:n_blocks
                collect_block_module_members!(;
                    module_index_per_gene = view(module_index_per_block_per_gene, block_index, :),
                    module_index_per_module_name = module_index_per_module_name_per_block[block_index],
                    regulator_positions_per_module = regulator_positions_per_module_per_block[block_index],
                    module_per_gene = read_column(module_reader, block_index),
                    regulator_position_per_gene,
                )
            end
            return nothing
        end
    end

    return (module_index_per_block_per_gene, regulator_positions_per_module_per_block)
end

# The module index of each gene in one block (numbered by first appearance) and the regulators of each module.
function collect_block_module_members!(;  # NOT COMPILED
    module_index_per_gene::AbstractVector{Int32},
    module_index_per_module_name::Dict{AbstractString, Int32},
    regulator_positions_per_module::Vector{Vector{Int32}},
    module_per_gene::AbstractVector{<:AbstractString},
    regulator_position_per_gene::AbstractVector{<:Integer},
)::Nothing
    for (gene_index, module_name) in enumerate(module_per_gene)
        if !isempty(module_name)
            module_index = get!(module_index_per_module_name, module_name) do
                push!(regulator_positions_per_module, Int32[])
                return Int32(length(regulator_positions_per_module))
            end
            module_index_per_gene[gene_index] = module_index
            regulator_position = regulator_position_per_gene[gene_index]
            if regulator_position > 0
                push!(regulator_positions_per_module[module_index], regulator_position)
            end
        end
    end
    return nothing
end

# The gene by gene matrix of the mean shared fractions. Only the regulator rows are ever filled, and only for the genes
# which changed somewhere, so it is stored sparse.
function sparse_shared_fractions(  # NOT COMPILED
    mean_shared_fraction_per_regulator_per_gene::Matrix{Float32},
    indices_of_regulator_genes::AbstractVector{<:Integer},
)::SparseMatrixCSC{Float32, Int32}
    n_genes = size(mean_shared_fraction_per_regulator_per_gene, 2)
    regulator_gene_indices = Int32[]
    gene_indices = Int32[]
    mean_shared_fractions = Float32[]

    for gene_index in 1:n_genes
        for (regulator_position, regulator_gene_index) in enumerate(indices_of_regulator_genes)
            mean_shared_fraction = mean_shared_fraction_per_regulator_per_gene[regulator_position, gene_index]
            if mean_shared_fraction > 0
                push!(regulator_gene_indices, Int32(regulator_gene_index))
                push!(gene_indices, Int32(gene_index))
                push!(mean_shared_fractions, mean_shared_fraction)
            end
        end
    end

    return sparse(regulator_gene_indices, gene_indices, mean_shared_fractions, n_genes, n_genes)
end

"""
    compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block!(;
        other_daf::DafWriter,
        base_daf::DafReader,
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set
[`matrix_of_correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block`](@ref). This is
the projected-metacells counterpart of
[`compute_matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block!`](@ref):
each cell is correlated against the metacell it was projected onto (never a member of, so the metacell is not
punctuated). This will also copy [`base_block_axis`](@ref) from the `base_daf` into the `other_daf` if needed.

# Other

$(CONTRACT1)

# Base

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(
    name = "other_daf",
    axes = [
        gene_axis(RequiredInput),
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        base_block_axis(GuaranteedOutput),
    ],
    data = [
        # The gene masks are read from `base_daf`; the other repository's may differ (e.g. it excludes the held-out
        # cross-validation gene bin) and are not consulted here.
        vector_of_is_excluded_per_gene(OptionalInput),
        vector_of_is_lateral_per_gene(OptionalInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        vector_of_projected_metacell_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block(
            CreatedOutput,
        ),
    ],
) Contract(
    name = "base_daf",
    axes = [
        gene_axis(RequiredInput),
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
    ],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        matrix_of_is_neighborhood_marker_per_gene_per_block(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_n_neighborhood_cells_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
    ],
) function compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block!(;
    other_daf::DafWriter,
    base_daf::DafReader,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    bin::Maybe{Integer} = nothing,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)

    @assert is_same_axis(; first_daf = base_daf, second_daf = other_daf, first_axis = "gene")

    if has_axis(other_daf, "base_block")
        @assert is_same_axis(;  # UNTESTED
            first_daf = other_daf,
            second_daf = base_daf,
            first_axis = "base_block",
            second_axis = "block",
        )
    else
        copy_axis!(source = base_daf, destination = other_daf, axis = "block", rename = "base_block"; overwrite)
    end

    # The other repository's cells may be a subset of the base repository's; map each cell to its base block by name
    # when the axes differ (otherwise score positionally).
    base_block_index_per_cell = base_block_index_per_other_cell(; base_daf, other_daf)

    # Each cell's projected metacell (never a metacell it was a member of, so the metacell is not punctuated below).
    stored_projected_metacell_name_per_cell = get_vector(other_daf, "cell", "projected_metacell")
    stored_metacell_index_per_cell = axis_indices(
        other_daf,
        "metacell",
        stored_projected_metacell_name_per_cell;
        allow_empty = true,
        allow_missing = true,
    )

    stored_total_UMIs_per_cell = get_vector(other_daf, "cell", "total_UMIs")
    stored_total_UMIs_per_metacell = get_vector(other_daf, "metacell", "total_UMIs")
    stored_UMIs_per_gene_per_cell = get_matrix(other_daf, "gene", "cell", "UMIs")
    stored_UMIs_per_gene_per_metacell = get_matrix(other_daf, "gene", "metacell", "UMIs")

    if bin === nothing
        stored_bin_per_gene = nothing
    else
        # The gene `bin` is a cross-validation property of the model (`other_daf`), not of the base repository, which
        # has no bins. It is not part of the contract, so read it from the unwrapped daf.
        daf = other_daf isa DataAxesFormats.Contracts.ContractDaf ? other_daf.daf : other_daf  # UNTESTED
        stored_bin_per_gene = get_vector(daf, "gene", "bin")  # UNTESTED
    end

    @barrier (base_daf::DafReader, other_daf::DafWriter) begin
        UMIs_per_gene_per_cell = stored_UMIs_per_gene_per_cell.array
        require_sparse_matrix(other_daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)

        correlation_per_gene_per_base_block, n_participating_cells_per_base_block =
            correlation_between_base_neighborhood_cells_and_metacells_per_gene_per_base_block(;
                base_daf,
                metacell_index_per_cell = stored_metacell_index_per_cell,
                total_UMIs_per_cell = plain_array(stored_total_UMIs_per_cell),
                UMIs_per_gene_per_cell,
                total_UMIs_per_metacell = plain_array(stored_total_UMIs_per_metacell),
                UMIs_per_gene_per_metacell = stored_UMIs_per_gene_per_metacell.array,
                punctuate = false,
                gene_fraction_regularization,
                base_block_index_per_cell,
            )

        set_matrix!(
            other_daf,
            "gene",
            "base_block",
            "correlation_between_base_neighborhood_cells_and_projected_metacells",
            bestify(correlation_per_gene_per_base_block);
            overwrite,
        )

        if bin === nothing
            is_in_bin_per_gene = nothing
        else
            is_in_bin_per_gene = plain_array(stored_bin_per_gene) .== bin  # UNTESTED
            @assert any(is_in_bin_per_gene)  # UNTESTED
            @assert !all(is_in_bin_per_gene)  # UNTESTED
        end

        log_base_neighborhood_correlation_means(;
            base_daf,
            correlation_per_gene_per_base_block,
            n_participating_cells_per_base_block,
            is_in_bin_per_gene,
            metacells_qualifier = "projected",
        )
    end

    return nothing
end

"""
    compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_punctuated_metacells_per_gene_per_base_block!(;
        other_daf::DafWriter,
        base_daf::DafReader,
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set
[`matrix_of_correlation_between_base_neighborhood_cells_and_projected_punctuated_metacells_per_gene_per_base_block`](@ref).
This is the projected counterpart of
[`compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block!`](@ref)
that punctuates (leaves out the cell's own UMIs) only where the cell is a member of the metacell it was projected onto
(its own metacell equals its projected metacell); the rest use the full metacell as in the plain projected case. This
will also copy [`base_block_axis`](@ref) from the `base_daf` into the `other_daf` if needed.

# Other

$(CONTRACT1)

# Base

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(
    name = "other_daf",
    axes = [
        gene_axis(RequiredInput),
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        base_block_axis(GuaranteedOutput),
    ],
    data = [
        # The gene masks are read from `base_daf`; the other repository's may differ (e.g. it excludes the held-out
        # cross-validation gene bin) and are not consulted here.
        vector_of_is_excluded_per_gene(OptionalInput),
        vector_of_is_lateral_per_gene(OptionalInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_projected_metacell_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_correlation_between_base_neighborhood_cells_and_projected_punctuated_metacells_per_gene_per_base_block(
            CreatedOutput,
        ),
    ],
) Contract(
    name = "base_daf",
    axes = [
        gene_axis(RequiredInput),
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
    ],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        matrix_of_is_neighborhood_marker_per_gene_per_block(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_n_neighborhood_cells_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
    ],
) function compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_punctuated_metacells_per_gene_per_base_block!(;
    other_daf::DafWriter,
    base_daf::DafReader,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    bin::Maybe{Integer} = nothing,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)

    @assert is_same_axis(; first_daf = base_daf, second_daf = other_daf, first_axis = "gene")

    if has_axis(other_daf, "base_block")
        @assert is_same_axis(;  # UNTESTED
            first_daf = other_daf,
            second_daf = base_daf,
            first_axis = "base_block",
            second_axis = "block",
        )
    else
        copy_axis!(source = base_daf, destination = other_daf, axis = "block", rename = "base_block"; overwrite)
    end

    # The other repository's cells may be a subset of the base repository's; map each cell to its base block by name
    # when the axes differ (otherwise score positionally).
    base_block_index_per_cell = base_block_index_per_other_cell(; base_daf, other_daf)

    # Each cell is correlated against its projected metacell; leave-one-out is applied only where that metacell is the
    # cell's own (a member of it), so held-out cells - projected onto a metacell they were never part of - are not
    # punctuated.
    stored_projected_metacell_name_per_cell = get_vector(other_daf, "cell", "projected_metacell")
    stored_metacell_index_per_cell = axis_indices(
        other_daf,
        "metacell",
        stored_projected_metacell_name_per_cell;
        allow_empty = true,
        allow_missing = true,
    )
    stored_own_metacell_index_per_cell = get_query(other_daf, "@ cell : metacell ?? 0 : index")

    stored_total_UMIs_per_cell = get_vector(other_daf, "cell", "total_UMIs")
    stored_total_UMIs_per_metacell = get_vector(other_daf, "metacell", "total_UMIs")
    stored_UMIs_per_gene_per_cell = get_matrix(other_daf, "gene", "cell", "UMIs")
    stored_UMIs_per_gene_per_metacell = get_matrix(other_daf, "gene", "metacell", "UMIs")

    if bin === nothing
        stored_bin_per_gene = nothing
    else
        # The gene `bin` is a cross-validation property of the model (`other_daf`), not of the base repository, which
        # has no bins. It is not part of the contract, so read it from the unwrapped daf.
        daf = other_daf isa DataAxesFormats.Contracts.ContractDaf ? other_daf.daf : other_daf  # UNTESTED
        stored_bin_per_gene = get_vector(daf, "gene", "bin")  # UNTESTED
    end

    @barrier (base_daf::DafReader, other_daf::DafWriter) begin
        own_metacell_index_per_cell = stored_own_metacell_index_per_cell.array
        is_punctuated_per_cell =
            (own_metacell_index_per_cell .> 0) .& (own_metacell_index_per_cell .== stored_metacell_index_per_cell)

        # A cell participates in the correlation if it was projected onto a metacell (and, when the cells are a subset
        # of the base repository, lies in a base block; `base_block_index_per_cell === nothing` means they share the
        # base axis).
        is_participating_per_cell = stored_metacell_index_per_cell .> 0
        if base_block_index_per_cell !== nothing
            is_participating_per_cell = is_participating_per_cell .& (base_block_index_per_cell .> 0)  # UNTESTED
        end
        n_participating_cells = sum(is_participating_per_cell)
        n_punctuated_cells = sum(is_punctuated_per_cell .& is_participating_per_cell)
        @debug (
            "Base neighborhood cells punctuated (members of their projected metacell): " *
            "$(n_punctuated_cells) out of $(n_participating_cells) " *
            "($(percent(n_punctuated_cells, n_participating_cells)))"
        ) _group = :mcs_results

        UMIs_per_gene_per_cell = stored_UMIs_per_gene_per_cell.array
        require_sparse_matrix(other_daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)

        correlation_per_gene_per_base_block, n_participating_cells_per_base_block =
            correlation_between_base_neighborhood_cells_and_metacells_per_gene_per_base_block(;
                base_daf,
                metacell_index_per_cell = stored_metacell_index_per_cell,
                total_UMIs_per_cell = plain_array(stored_total_UMIs_per_cell),
                UMIs_per_gene_per_cell,
                total_UMIs_per_metacell = plain_array(stored_total_UMIs_per_metacell),
                UMIs_per_gene_per_metacell = stored_UMIs_per_gene_per_metacell.array,
                punctuate = false,
                gene_fraction_regularization,
                base_block_index_per_cell,
                is_punctuated_per_cell,
            )

        set_matrix!(
            other_daf,
            "gene",
            "base_block",
            "correlation_between_base_neighborhood_cells_and_projected_punctuated_metacells",
            bestify(correlation_per_gene_per_base_block);
            overwrite,
        )

        if bin === nothing
            is_in_bin_per_gene = nothing
        else
            is_in_bin_per_gene = plain_array(stored_bin_per_gene) .== bin  # UNTESTED
            @assert any(is_in_bin_per_gene)  # UNTESTED
            @assert !all(is_in_bin_per_gene)  # UNTESTED
        end

        log_base_neighborhood_correlation_means(;
            base_daf,
            correlation_per_gene_per_base_block,
            n_participating_cells_per_base_block,
            is_in_bin_per_gene,
            metacells_qualifier = "projected-punctuated",
        )
    end

    return nothing
end

"""
    compute_vector_of_type_per_block_by_metacells!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_type_per_block`](@ref) by using the type of the metacells grouped into each block. The most
frequent ("mode") of the type is used for each block. This method is used when metacells are annotated with types (which
is typically a supervised process).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_block_per_metacell(RequiredInput),
        vector_of_type_per_metacell(RequiredInput),
        vector_of_type_per_block(CreatedOutput),
    ],
) function compute_vector_of_type_per_block_by_metacells!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_type_per_block = daf["@ metacell : type / block =@ >> Mode"]
    @barrier daf::DafWriter begin
        set_vector!(daf, "block", "type", stored_type_per_block.array; overwrite)
    end
    return nothing
end

"""
    compute_vector_of_type_per_block_by_cells!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_type_per_block`](@ref) by using the type of the metacells grouped into each block. The most
frequent ("mode") of the type is used for each block. This method is used when cells are annotated with types (typically
when importing single-cell data with type annotations).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [cell_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_type_per_metacell(RequiredInput),
        vector_of_type_per_block(CreatedOutput),
    ],
) function compute_vector_of_type_per_block_by_cells!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_type_per_block = daf["@ cell [ metacell != '' ] : metacell : type / metacell : block =@ >> Mode"]
    @barrier daf::DafWriter begin
        set_vector!(daf, "block", "type", stored_type_per_block.array; overwrite)
    end
    return nothing
end

"""
    compute_vector_of_type_per_cell_by_blocks!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_type_per_cell`](@ref) by using the type of the blocks the metacells of the cells belong to.
This method is used when blocks are annotated with types (which is typically a supervised process).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [cell_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_type_per_block(RequiredInput),
        vector_of_type_per_cell(CreatedOutput),
    ],
) function compute_vector_of_type_per_cell_by_blocks!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_type_per_cell = daf["@ cell : metacell ?? '' : block : type"]
    @barrier daf::DafWriter begin
        set_vector!(daf, "cell", "type", stored_type_per_cell.array; overwrite)
    end
    return nothing
end

"""
    compute_vector_of_type_per_metacell_by_blocks!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_type_per_metacell`](@ref) by using the type of the blocks the metacells belong to. This
method is used when blocks are annotated with types (which is typically a supervised process).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_block_per_metacell(RequiredInput),
        vector_of_type_per_block(RequiredInput),
        vector_of_type_per_metacell(CreatedOutput),
    ],
) function compute_vector_of_type_per_metacell_by_blocks!(  # NOT COMPILED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    stored_type_per_metacell = daf["@ metacell : block : type"]
    @barrier daf::DafWriter begin
        set_vector!(daf, "metacell", "type", stored_type_per_metacell.array; overwrite)
    end
    return nothing
end

"""
    function compute_blocks_2d_umap_by_metacells!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_umap_x_per_block`](@ref) and [`vector_of_umap_y_per_block`](@ref) by taking the mean of
the 2D UMAP coordinates of the metacells in each block.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_block_per_metacell(RequiredInput),
        vector_of_umap_x_per_metacell(RequiredInput),
        vector_of_umap_y_per_metacell(RequiredInput),
        vector_of_umap_x_per_block(CreatedOutput),
        vector_of_umap_y_per_block(CreatedOutput),
    ],
) function compute_blocks_2d_umap_by_metacells!(  # NOT COMPILED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    stored_umap_x_per_block = daf["@ metacell : umap_x / block =@ >> Mean"]
    stored_umap_y_per_block = daf["@ metacell : umap_y / block =@ >> Mean"]
    @barrier daf::DafWriter begin
        set_vector!(daf, "block", "umap_x", stored_umap_x_per_block.array; overwrite)
        set_vector!(daf, "block", "umap_y", stored_umap_y_per_block.array; overwrite)
    end
    return nothing
end

"""
    function compute_blocks_3d_umap_by_metacells!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_umap_u_per_block`](@ref), [`vector_of_umap_v_per_block`](@ref) and
[`vector_of_umap_w_per_block`](@ref) by taking the mean of the 3D UMAP coordinates of the metacells in each block.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [
        vector_of_block_per_metacell(RequiredInput),
        vector_of_umap_u_per_metacell(RequiredInput),
        vector_of_umap_v_per_metacell(RequiredInput),
        vector_of_umap_w_per_metacell(RequiredInput),
        vector_of_umap_u_per_block(CreatedOutput),
        vector_of_umap_v_per_block(CreatedOutput),
        vector_of_umap_w_per_block(CreatedOutput),
    ],
) function compute_blocks_3d_umap_by_metacells!(  # NOT COMPILED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    stored_umap_u_per_block = daf["@ metacell : umap_u / block =@ >> Mean"]
    stored_umap_v_per_block = daf["@ metacell : umap_v / block =@ >> Mean"]
    stored_umap_w_per_block = daf["@ metacell : umap_w / block =@ >> Mean"]
    @barrier daf::DafWriter begin
        set_vector!(daf, "block", "umap_u", stored_umap_u_per_block.array; overwrite)
        set_vector!(daf, "block", "umap_v", stored_umap_v_per_block.array; overwrite)
        set_vector!(daf, "block", "umap_w", stored_umap_w_per_block.array; overwrite)
    end
    return nothing
end

"""
    compute_matrix_of_is_in_environment_per_metacell_per_block!(
        daf::DafWriter;
        max_environment_metacell_relative_distance::AbstractFloat =
            $(DEFAULT.max_environment_metacell_relative_distance),
        environment_distance_base_quantile::AbstractFloat = $(DEFAULT.environment_distance_base_quantile),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_is_in_environment_per_metacell_per_block`](@ref). The environment of each block starts with
all the metacells of the blocks in its neighborhood, and adds any metacell whose root mean square distance to the
block's metacells is at most `max_environment_metacell_relative_distance` times the block's basis distance: the
`environment_distance_base_quantile` quantile of the root mean square distance of the block's neighborhood metacells to
the block metacells. This larger (environment) region of the manifold gives us more metacells for estimating local gene
programs (modules).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [block_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_is_in_environment_per_metacell_per_block(CreatedOutput),
    ],
) function compute_matrix_of_is_in_environment_per_metacell_per_block!(
    daf::DafWriter;
    max_environment_metacell_relative_distance::AbstractFloat = 0.5,
    environment_distance_base_quantile::AbstractFloat = 0.95,
    overwrite::Bool = false,
)::Nothing
    @assert max_environment_metacell_relative_distance >= 0
    @assert 0 < environment_distance_base_quantile <= 1

    stored_is_in_neighborhood_per_other_block_per_base_block = get_matrix(daf, "block", "block", "is_in_neighborhood")
    stored_rms_distance_per_metacell_per_block =
        get_matrix(daf, "metacell", "block", "rms_euclidean_skeleton_fold_distance")
    stored_block_index_per_metacell = get_query(daf, "@ metacell : block : index")

    n_blocks = axis_length(daf, "block")

    @barrier daf::DafWriter begin
        is_in_neighborhood_per_other_block_per_base_block =
            plain_array(stored_is_in_neighborhood_per_other_block_per_base_block)
        rms_distance_per_metacell_per_block = plain_array(stored_rms_distance_per_metacell_per_block)
        block_index_per_metacell = stored_block_index_per_metacell.array

        is_in_neighborhood_per_metacell_per_block =
            is_in_neighborhood_per_other_block_per_base_block[block_index_per_metacell, :]

        # Seed each block's environment with the metacells of the blocks in its neighborhood.
        is_in_environment_per_metacell_per_block = copy(is_in_neighborhood_per_metacell_per_block)

        # Add any metacell whose root mean square distance to a block's metacells is within the relative threshold of
        # the block's basis distance: the `environment_distance_base_quantile` quantile of the root mean square distance
        # of the block's neighborhood metacells to the block's metacells. Per-block work scales with the neighborhood
        # metacell count; weight blocks heaviest-first by that count.
        n_neighborhood_metacells_per_block = vec(sum(is_in_neighborhood_per_metacell_per_block; dims = 1))
        basis_distance_per_block = Vector{Float32}(undef, n_blocks)
        parallel_loop_wo_rng(
            1:n_blocks;
            weights = n_neighborhood_metacells_per_block,
            progress = DebugProgress(
                sum(n_neighborhood_metacells_per_block);
                group = :mcs_loops,
                desc = "basis_distance_per_block",
            ),
        ) do block_index
            @views is_in_neighborhood_per_metacell = is_in_neighborhood_per_metacell_per_block[:, block_index]
            @views rms_distance_per_metacell = rms_distance_per_metacell_per_block[:, block_index]
            distance_per_neighborhood_metacell = rms_distance_per_metacell[is_in_neighborhood_per_metacell]
            basis_distance_per_block[block_index] =
                quantile(distance_per_neighborhood_metacell, environment_distance_base_quantile)
            return nothing
        end
        threshold_per_block = max_environment_metacell_relative_distance .* basis_distance_per_block
        is_in_environment_per_metacell_per_block .|=
            rms_distance_per_metacell_per_block .<= transpose(threshold_per_block)

        set_matrix!(
            daf,
            "metacell",
            "block",
            "is_in_environment",
            bestify(is_in_environment_per_metacell_per_block);
            overwrite,
        )
    end
    return nothing
end

end  # module
