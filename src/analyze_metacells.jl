"""
Do simple metacells analysis.
"""
module AnalyzeMetacells

export compute_matrix_of_UMIs_per_gene_per_metacell!
export compute_matrix_of_correlation_between_markers_per_gene_per_gene!
export compute_matrix_of_correlation_per_gene_per_gene_of_subset_of_metacells!
export compute_matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell!
export compute_matrix_of_linear_fraction_per_gene_per_metacell!
export compute_matrix_of_log_linear_fraction_per_gene_per_metacell!
export compute_metacells_2d_umap!
export compute_metacells_3d_umap!
export compute_vector_of_correlation_between_cells_and_projected_punctuated_metacells_per_gene!
export compute_vector_of_correlation_between_cells_and_punctuated_metacells_per_gene!
export compute_vector_of_n_cells_per_metacell!
export compute_vector_of_total_UMIs_per_metacell!
export compute_vector_of_type_per_cell_by_metacells!
export compute_vector_of_type_per_metacell_by_cells!

using Base.Threads
using DataAxesFormats
using Distances
using Distributions
using MultipleTesting
using NearestNeighbors
using TanayLabUtilities
using Random
using SparseArrays
using StatsBase
using UMAP

using ..AnalyzeCells
using ..Defaults
using ..Contracts

import ..AnalyzeCells.fill_dense_column!
import ..AnalyzeCells.indices_of_positive_entries
import ..Contracts.get_sparse_matrix
import ..Contracts.require_sparse_matrix
import Base.Checked.checked_add
import Random.default_rng
import SparseArrays.AbstractSparseMatrixCSC
import UMAP.NND.HeapKNNGraph

# Needed because of JET:
import Metacells.Contracts.cell_axis
import Metacells.Contracts.gene_axis
import Metacells.Contracts.matrix_of_correlation_between_markers_per_gene_per_gene
import Metacells.Contracts.matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell
import Metacells.Contracts.matrix_of_linear_fraction_per_gene_per_metacell
import Metacells.Contracts.matrix_of_log_linear_fraction_per_gene_per_metacell
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_cell
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_metacell
import Metacells.Contracts.metacell_axis
import Metacells.Contracts.vector_of_correlation_between_cells_and_projected_punctuated_metacells_per_gene
import Metacells.Contracts.vector_of_correlation_between_cells_and_punctuated_metacells_per_gene
import Metacells.Contracts.vector_of_is_excluded_per_cell
import Metacells.Contracts.vector_of_is_excluded_per_gene
import Metacells.Contracts.vector_of_is_lateral_per_gene
import Metacells.Contracts.vector_of_is_marker_per_gene
import Metacells.Contracts.vector_of_is_skeleton_per_gene
import Metacells.Contracts.vector_of_metacell_per_cell
import Metacells.Contracts.vector_of_projected_metacell_per_cell
import Metacells.Contracts.vector_of_n_cells_per_metacell
import Metacells.Contracts.vector_of_total_UMIs_per_cell
import Metacells.Contracts.vector_of_total_UMIs_per_metacell
import Metacells.Contracts.vector_of_type_per_cell
import Metacells.Contracts.vector_of_type_per_metacell
import Metacells.Contracts.vector_of_umap_u_per_metacell
import Metacells.Contracts.vector_of_umap_v_per_metacell
import Metacells.Contracts.vector_of_umap_w_per_metacell
import Metacells.Contracts.vector_of_umap_x_per_metacell
import Metacells.Contracts.vector_of_umap_y_per_metacell

"""
    function compute_vector_of_n_cells_per_metacell!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_n_cells_per_metacell`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), cell_axis(RequiredInput)],
    data = [vector_of_metacell_per_cell(RequiredInput), vector_of_n_cells_per_metacell(CreatedOutput)],
) function compute_vector_of_n_cells_per_metacell!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_n_cells_per_metacell = daf["@ cell / metacell =@ >> Count"]
    @barrier daf::DafWriter begin
        n_cells_per_metacell = stored_n_cells_per_metacell.array
        set_vector!(daf, "metacell", "n_cells", n_cells_per_metacell; overwrite)
        @debug "Mean cells in metacell: $(mean(n_cells_per_metacell))" _group = :mcs_results
    end
    return nothing
end

"""
    function compute_matrix_of_UMIs_per_gene_per_metacell!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_UMIs_per_gene_per_metacell`](@ref). The cells' UMIs are read once, in storage order. Every
metacell must have at least one cell.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [cell_axis(RequiredInput), gene_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(CreatedOutput),
    ],
) function compute_matrix_of_UMIs_per_gene_per_metacell!(daf::DafWriter; overwrite::Bool = false)::Nothing
    n_metacells = axis_length(daf, "metacell")
    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    metacell_index_per_cell = axis_indices(daf, "metacell", get_vector(daf, "cell", "metacell"); allow_empty = true)
    @barrier daf::DafWriter begin
        require_sparse_matrix(daf, "gene", "cell", "UMIs", stored_UMIs_per_gene_per_cell.array)
        UMIs_per_gene_per_metacell = sum_UMIs_per_gene_per_metacell(;
            metacell_index_per_cell,
            n_metacells,
            UMIs_per_gene_per_cell = canonical_array(stored_UMIs_per_gene_per_cell.array),
        )
        set_matrix!(daf, "gene", "metacell", "UMIs", bestify(UMIs_per_gene_per_metacell); overwrite)
    end
    return nothing
end

# The sums of the UMIs per gene of the cells of each metacell, in one sweep over the cells that have a metacell, in
# storage order.
function sum_UMIs_per_gene_per_metacell(;
    metacell_index_per_cell::AbstractVector{<:Integer},
    n_metacells::Integer,
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
)::Matrix{UInt32}
    @assert UMIs_per_gene_per_cell isa AbstractSparseMatrixCSC
    is_used_per_metacell = zeros(Bool, n_metacells)
    for metacell_index in metacell_index_per_cell
        if metacell_index > 0
            is_used_per_metacell[metacell_index] = true
        end
    end
    @assert all(is_used_per_metacell) "a metacell has no cells"

    UMIs_per_gene_per_metacell = zeros(UInt32, size(UMIs_per_gene_per_cell, 1), n_metacells)
    lock_per_metacell = SpinLock[SpinLock() for _ in 1:n_metacells]
    parallel_foreach_column_wo_rng(
        UMIs_per_gene_per_cell;
        columns = indices_of_positive_entries(metacell_index_per_cell),
        name = "sum_UMIs_per_gene_per_metacell",
    ) do _, cell_index, UMIs_per_gene
        metacell_index = metacell_index_per_cell[cell_index]
        add_cell_UMIs_to_metacell!(
            UMIs_per_gene_per_metacell,
            lock_per_metacell[metacell_index],
            metacell_index,
            SparseArrays.nonzeroinds(UMIs_per_gene),
            nonzeros(UMIs_per_gene),
        )
        return nothing
    end
    return UMIs_per_gene_per_metacell
end

# Add the UMIs of a cell to the UMIs per gene of its metacell, or subtract them if `is_subtracted`, under the metacell's
# lock. A sum that doesn't fit in a `UInt32` is an error.
@inline function add_cell_UMIs_to_metacell!(
    UMIs_per_gene_per_metacell::AbstractMatrix{UInt32},
    metacell_lock::SpinLock,
    metacell_index::Integer,
    gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer};
    is_subtracted::Bool = false,
)::Nothing
    lock(metacell_lock)
    try
        @inbounds for stored_index in eachindex(gene_index_per_stored)
            gene_index = gene_index_per_stored[stored_index]
            UMIs = UInt32(UMIs_per_stored[stored_index])
            if is_subtracted
                @assert UMIs_per_gene_per_metacell[gene_index, metacell_index] >= UMIs
                UMIs_per_gene_per_metacell[gene_index, metacell_index] -= UMIs
            else
                UMIs_per_gene_per_metacell[gene_index, metacell_index] =
                    checked_add(UMIs_per_gene_per_metacell[gene_index, metacell_index], UMIs)
            end
        end
    finally
        unlock(metacell_lock)
    end
    return nothing
end

"""
    function compute_vector_of_total_UMIs_per_metacell!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_total_UMIs_per_metacell`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_gene(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        vector_of_total_UMIs_per_metacell(CreatedOutput),
    ],
) function compute_vector_of_total_UMIs_per_metacell!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_total_UMIs_per_metacell = daf["@ metacell @ gene [ ! is_excluded ] :: UMIs >| Sum"]
    @barrier daf::DafWriter begin
        total_UMIs_per_metacell = stored_total_UMIs_per_metacell.array
        set_vector!(daf, "metacell", "total_UMIs", total_UMIs_per_metacell; overwrite)
        @debug "Mean UMIs in metacell: $(mean(total_UMIs_per_metacell))" _group = :mcs_results
    end
    return nothing
end

"""
    function compute_matrix_of_linear_fraction_per_gene_per_metacell!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_linear_fraction_per_gene_per_metacell`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_gene(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_metacell(CreatedOutput),
    ],
) function compute_matrix_of_linear_fraction_per_gene_per_metacell!(daf::DafWriter; overwrite::Bool = false)::Nothing
    n_genes = axis_length(daf, "gene")
    n_metacells = axis_length(daf, "metacell")

    stored_indices_of_included_genes = get_query(daf, "@ gene [ ! is_excluded ] : index")
    stored_UMIs_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "UMIs")
    stored_total_UMIs_per_metacell = get_vector(daf, "metacell", "total_UMIs")

    @barrier daf::DafWriter begin
        indices_of_included_genes = stored_indices_of_included_genes.array
        UMIs_per_metacell_per_gene = stored_UMIs_per_metacell_per_gene.array
        total_UMIs_per_metacell = plain_array(stored_total_UMIs_per_metacell)
        @assert all(>(0), total_UMIs_per_metacell) "a metacell has no UMIs in the included genes"

        linear_fraction_per_metacell_per_gene = zeros(Float32, n_metacells, n_genes)
        parallel_foreach_column_wo_rng(
            UMIs_per_metacell_per_gene;
            columns = indices_of_included_genes,
            name = "linear_fraction_per_metacell_per_gene",
        ) do _, gene_index, UMIs_per_metacell
            fill_linear_fraction_column!(
                view(linear_fraction_per_metacell_per_gene, :, gene_index),
                UMIs_per_metacell,
                total_UMIs_per_metacell,
            )
            return nothing
        end
        set_matrix!(
            daf,
            "metacell",
            "gene",
            "linear_fraction",
            bestify(linear_fraction_per_metacell_per_gene);
            overwrite,
        )
    end

    return nothing
end

# Set the `linear_fraction_per_metacell` of a gene to its `UMIs_per_metacell` divided by the `total_UMIs_per_metacell`.
# Only the stored values of a sparse column are visited, so the others must already be zero.
function fill_linear_fraction_column!(
    linear_fraction_per_metacell::AbstractVector{<:AbstractFloat},
    UMIs_per_metacell::SparseArrays.SparseVectorUnion{<:Integer},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
)::Nothing
    @inbounds for (metacell_index, UMIs) in
                  zip(SparseArrays.nonzeroinds(UMIs_per_metacell), nonzeros(UMIs_per_metacell))
        linear_fraction_per_metacell[metacell_index] = UMIs / total_UMIs_per_metacell[metacell_index]
    end
    return nothing
end

function fill_linear_fraction_column!(
    linear_fraction_per_metacell::AbstractVector{<:AbstractFloat},
    UMIs_per_metacell::AbstractVector{<:Integer},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
)::Nothing
    @. linear_fraction_per_metacell = UMIs_per_metacell / total_UMIs_per_metacell
    return nothing
end

"""
    function compute_matrix_of_log_linear_fraction_per_gene_per_metacell!(
        daf::DafWriter;
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_log_linear_fraction_per_gene_per_metacell`](@ref). This adds the
`gene_fraction_regularization` to deal with zero fractions.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        matrix_of_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(CreatedOutput),
    ],
) function compute_matrix_of_log_linear_fraction_per_gene_per_metacell!(
    daf::DafWriter;
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "linear_fraction")
    @barrier daf::DafWriter begin
        empty_dense_matrix!(
            daf,
            "metacell",
            "gene",
            "log_linear_fraction",
            Float32;
            overwrite,
        ) do log_fraction_per_metacell_per_gene
            fill_log_linear_fraction_per_metacell_per_gene!(;
                log_fraction_per_metacell_per_gene,
                fraction_per_metacell_per_gene,
                gene_fraction_regularization,
            )
            return nothing
        end
    end
    return nothing
end

# Each gene's column is read once into the gene's output column, and its log is taken in place.
function fill_log_linear_fraction_per_metacell_per_gene!(;
    log_fraction_per_metacell_per_gene::AbstractMatrix{Float32},
    fraction_per_metacell_per_gene::AbstractMatrix{<:AbstractFloat},
    gene_fraction_regularization::Float32,
)::Nothing
    n_genes = size(log_fraction_per_metacell_per_gene, 2)
    parallel_foreach_column_wo_rng(
        fraction_per_metacell_per_gene;
        name = "log_linear_fraction_per_gene_per_metacell",
        progress = DebugProgress(n_genes; group = :mcs_loops, desc = "log_linear_fraction_per_gene_per_metacell"),
        progress_chunk = 100,
    ) do _, gene_index, fraction_per_metacell
        fill_column!(log_fraction_per_metacell_per_gene, gene_index) do log_fraction_per_metacell
            fill_dense_column!(log_fraction_per_metacell, fraction_per_metacell)
            @checked_turbo for metacell_index in eachindex(log_fraction_per_metacell)
                log_fraction_per_metacell[metacell_index] =
                    log2(log_fraction_per_metacell[metacell_index] + gene_fraction_regularization)
            end
            return nothing
        end
        return nothing
    end
    return nothing
end

# The `n_neighbors` nearest other points (columns) of each point, by Euclidean distance. The edges of each point are
# consecutive in the result, `n_neighbors` per point, sorted by the neighbor index.
function nearest_neighbors_per_point(
    point_per_dimension_per_point::AbstractMatrix{T},
    n_neighbors::Integer,
)::Tuple{Vector{Int}, Vector{T}} where {T <: AbstractFloat}
    n_points = size(point_per_dimension_per_point, 2)
    @assert 0 < n_neighbors < n_points
    tree = KDTree(point_per_dimension_per_point)  # NOJET

    neighbor_index_per_edge = Vector{Int}(undef, n_neighbors * n_points)
    distance_per_edge = Vector{T}(undef, n_neighbors * n_points)
    parallel_loop_wo_rng(
        1:n_points;
        name = "nearest_neighbors_per_point",
        progress = DebugProgress(n_points; group = :mcs_loops, desc = "nearest_neighbors_per_point"),
        progress_chunk = 100,
    ) do point_index
        neighbor_index_per_neighbor, distance_per_neighbor =
            knn(tree, view(point_per_dimension_per_point, :, point_index), n_neighbors, false, ==(point_index))
        order_per_neighbor = sortperm(neighbor_index_per_neighbor)
        edge_indices = ((point_index - 1) * n_neighbors + 1):(point_index * n_neighbors)
        neighbor_index_per_edge[edge_indices] .= neighbor_index_per_neighbor[order_per_neighbor]
        distance_per_edge[edge_indices] .= distance_per_neighbor[order_per_neighbor]
        return nothing
    end

    return (neighbor_index_per_edge, distance_per_edge)
end

# A new matrix of the log (base 2) of the linear fraction of each skeleton gene in each metacell, adding the
# `gene_fraction_regularization` to deal with zero fractions. It never shares memory with the `daf`, so the caller may
# modify it.
Base.@nospecializeinfer function new_log_linear_fraction_per_skeleton_per_metacell(
    @nospecialize(daf::DafReader);
    gene_fraction_regularization::AbstractFloat,
)::Matrix{Float32}
    linear_fraction_per_skeleton_per_metacell = daf["@ gene [ is_skeleton ] @ metacell :: linear_fraction"]
    regularization = Float32(gene_fraction_regularization)
    return @barrier begin
        log_linear_fraction_per_skeleton_per_metacell =
            densify(linear_fraction_per_skeleton_per_metacell.array; eltype = Float32, copy = true)
        log_linear_fraction_per_skeleton_per_metacell .=
            log2.(log_linear_fraction_per_skeleton_per_metacell .+ regularization)
        log_linear_fraction_per_skeleton_per_metacell
    end
end

"""
    function compute_matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell!(
        daf::DafWriter;
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        n_neighbors::Integer = $(DEFAULT.n_neighbors),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell`](@ref). Each metacell gets
its `n_neighbors` nearest other metacells.

!!! note

    We use a higher regularization here even though these are fractions for metacells to avoid over-sensitivity for
    differences in weakly-expressed genes between the metacells. Unlike other fold factors, this does not require each
    gene to be based on at least `MIN_SIGNIFICANT_GENE_UMIS`. Counting such a gene as zero would make metacells with
    fewer UMIs seem closer to all other metacells. Instead, the high regularization reduces the effect of these genes.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), gene_axis(RequiredInput)],
    data = [
        vector_of_is_skeleton_per_gene(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell(CreatedOutput),
    ],
) function compute_matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell!(
    daf::DafWriter;
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    n_neighbors::Integer = 15,
    overwrite::Bool = false,
)::Nothing
    n_metacells = axis_length(daf, "metacell")
    @assert gene_fraction_regularization > 0
    @assert 0 < n_neighbors < n_metacells
    log_linear_fraction_per_skeleton_per_metacell =
        new_log_linear_fraction_per_skeleton_per_metacell(daf; gene_fraction_regularization)
    neighbor_index_per_edge, distance_per_edge =
        nearest_neighbors_per_point(log_linear_fraction_per_skeleton_per_metacell, n_neighbors)
    @assert all(distance_per_edge .> 0)

    knn_distance_per_metacell_per_metacell = SparseMatrixCSC(
        n_metacells,
        n_metacells,
        collect(1:n_neighbors:(n_neighbors * n_metacells + 1)),
        neighbor_index_per_edge,
        distance_per_edge,
    )
    set_matrix!(
        daf,
        "metacell",
        "metacell",
        "knn_euclidean_skeleton_fold_distance",
        knn_distance_per_metacell_per_metacell;
        overwrite,
    )
    return nothing
end

"""
    function compute_vector_of_correlation_between_cells_and_punctuated_metacells_per_gene!(
        daf::DafWriter;
        gene_fraction_regularization::AbstractFloat = (DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_correlation_between_cells_and_punctuated_metacells_per_gene`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), gene_axis(RequiredInput), cell_axis(RequiredInput)],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        vector_of_correlation_between_cells_and_punctuated_metacells_per_gene(CreatedOutput),
    ],
) function compute_vector_of_correlation_between_cells_and_punctuated_metacells_per_gene!(
    daf::DafWriter;
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    n_genes = axis_length(daf, "gene")

    # Only marker genes are correlated (every consumer uses a subset of the markers); zero for non-marker genes.
    stored_index_per_included_gene = get_query(daf, "@ gene [ is_marker ] : index")

    # The grouped cells form a single block, each correlated against its own metacell without its own UMIs.
    stored_metacell_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : index")
    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    stored_total_UMIs_per_cell = get_vector(daf, "cell", "total_UMIs")
    stored_UMIs_per_gene_per_metacell = get_matrix(daf, "gene", "metacell", "UMIs")
    stored_total_UMIs_per_metacell = get_vector(daf, "metacell", "total_UMIs")
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_is_lateral_per_gene = get_vector(daf, "gene", "is_lateral")

    @barrier daf::DafWriter begin
        metacell_index_per_cell = stored_metacell_index_per_cell.array
        own_block_index_per_cell = Int[metacell_index > 0 ? 1 : 0 for metacell_index in metacell_index_per_cell]
        UMIs_per_gene_per_cell = stored_UMIs_per_gene_per_cell.array
        require_sparse_matrix(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)

        correlation_between_cells_and_punctuated_metacells_per_gene_per_block = zeros(Float32, n_genes, 1)
        own_block_punctuated_correlation_per_gene_per_block!(
            correlation_between_cells_and_punctuated_metacells_per_gene_per_block,
            own_block_index_per_cell,
            trues(1, 1),
            UMIs_per_gene_per_cell,
            plain_array(stored_total_UMIs_per_cell),
            metacell_index_per_cell,
            stored_UMIs_per_gene_per_metacell.array,
            plain_array(stored_total_UMIs_per_metacell),
            stored_index_per_included_gene.array,
            gene_fraction_regularization;
            name = "correlation_between_cells_and_punctuated_metacells_per_gene",
        )
        correlation_between_cells_and_punctuated_metacells_per_gene =
            vec(correlation_between_cells_and_punctuated_metacells_per_gene_per_block)

        set_vector!(
            daf,
            "gene",
            "correlation_between_cells_and_punctuated_metacells",
            correlation_between_cells_and_punctuated_metacells_per_gene;
            overwrite,
        )

        is_pertinent_marker_per_gene =
            plain_array(stored_is_marker_per_gene) .& .!plain_array(stored_is_lateral_per_gene)
        @debug (
            "Mean correlation of pertinent marker genes between cells and their punctuated metacells: " *
            "$(mean(correlation_between_cells_and_punctuated_metacells_per_gene[is_pertinent_marker_per_gene]))"
        ) _group = :mcs_results
    end

    return nothing
end

"""
    function compute_vector_of_correlation_between_cells_and_projected_punctuated_metacells_per_gene!(
        daf::DafWriter;
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_correlation_between_cells_and_projected_punctuated_metacells_per_gene`](@ref), that is,
correlate each cell with the metacell it was projected onto rather than with the one it belongs to.

A cell which is a member of the metacell it was projected onto is left out of it, exactly as
[`compute_vector_of_correlation_between_cells_and_punctuated_metacells_per_gene!`](@ref) does, since otherwise it would
be correlated partly against its own UMIs. A cell projected onto some other metacell is not a part of it, so there is
nothing to leave out and the whole metacell is used.

This therefore differs from
[`compute_vector_of_correlation_between_cells_and_projected_metacells!`](@ref
Metacells.ProjectCells.compute_vector_of_correlation_between_cells_and_projected_metacells!) only when a repository was
projected onto itself - which is also when the difference matters most, since a grouping which placed its cells well
projects most of them back onto their own metacells.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), gene_axis(RequiredInput), cell_axis(RequiredInput)],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_projected_metacell_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        vector_of_correlation_between_cells_and_projected_punctuated_metacells_per_gene(CreatedOutput),
    ],
) function compute_vector_of_correlation_between_cells_and_projected_punctuated_metacells_per_gene!(
    daf::DafWriter;
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    n_genes = axis_length(daf, "gene")

    # Only marker genes are correlated (every consumer uses a subset of the markers); zero for non-marker genes.
    stored_index_per_included_gene = get_query(daf, "@ gene [ is_marker ] : index")

    # The cells which were projected onto some metacell form a single block; one which was not is correlated with
    # nothing. Where a cell was projected onto the metacell it belongs to, its own UMIs are what have to come out; where
    # it was projected elsewhere, it is not a part of that metacell to begin with.
    stored_projected_metacell_per_cell = get_vector(daf, "cell", "projected_metacell")
    stored_metacell_per_cell = get_vector(daf, "cell", "metacell")
    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    stored_total_UMIs_per_cell = get_vector(daf, "cell", "total_UMIs")
    stored_UMIs_per_gene_per_metacell = get_matrix(daf, "gene", "metacell", "UMIs")
    stored_total_UMIs_per_metacell = get_vector(daf, "metacell", "total_UMIs")
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_is_lateral_per_gene = get_vector(daf, "gene", "is_lateral")
    projected_metacell_index_per_cell =
        axis_indices(daf, "metacell", stored_projected_metacell_per_cell; allow_empty = true)

    @barrier daf::DafWriter begin
        projected_metacell_per_cell = plain_array(stored_projected_metacell_per_cell)
        metacell_per_cell = plain_array(stored_metacell_per_cell)
        own_block_index_per_cell =
            Int[metacell_index > 0 ? 1 : 0 for metacell_index in projected_metacell_index_per_cell]
        is_punctuated_per_cell = metacell_per_cell .== projected_metacell_per_cell
        UMIs_per_gene_per_cell = stored_UMIs_per_gene_per_cell.array
        require_sparse_matrix(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)

        correlation_between_cells_and_projected_punctuated_metacells_per_gene_per_block = zeros(Float32, n_genes, 1)
        own_block_punctuated_correlation_per_gene_per_block!(
            correlation_between_cells_and_projected_punctuated_metacells_per_gene_per_block,
            own_block_index_per_cell,
            trues(1, 1),
            UMIs_per_gene_per_cell,
            plain_array(stored_total_UMIs_per_cell),
            projected_metacell_index_per_cell,
            stored_UMIs_per_gene_per_metacell.array,
            plain_array(stored_total_UMIs_per_metacell),
            stored_index_per_included_gene.array,
            gene_fraction_regularization;
            is_punctuated_per_cell,
            name = "correlation_between_cells_and_projected_punctuated_metacells_per_gene",
        )
        correlation_between_cells_and_projected_punctuated_metacells_per_gene =
            vec(correlation_between_cells_and_projected_punctuated_metacells_per_gene_per_block)

        set_vector!(
            daf,
            "gene",
            "correlation_between_cells_and_projected_punctuated_metacells",
            correlation_between_cells_and_projected_punctuated_metacells_per_gene;
            overwrite,
        )

        is_pertinent_marker_per_gene =
            plain_array(stored_is_marker_per_gene) .& .!plain_array(stored_is_lateral_per_gene)
        @debug (
            "Mean correlation of pertinent marker genes between cells and their projected punctuated metacells: " *
            "$(mean(
                correlation_between_cells_and_projected_punctuated_metacells_per_gene[is_pertinent_marker_per_gene]
            ))"
        ) _group = :mcs_results
    end

    return nothing
end

"""
    function compute_vector_of_type_per_cell_by_metacells!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_type_per_cell`](@ref) by using the type of the metacell each cell belongs to. Cells that do
not belong to any metacells (including excluded cells) are given an empty type. This method is used when metacells are
annotated with types (which is typically a supervised process).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), cell_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_type_per_metacell(RequiredInput),
        vector_of_type_per_cell(CreatedOutput),
    ],
) function compute_vector_of_type_per_cell_by_metacells!(  # NOT COMPILED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    stored_type_per_cell = daf["@ cell : metacell ?? '' : type"]
    @barrier daf::DafWriter begin
        set_vector!(daf, "cell", "type", stored_type_per_cell.array; overwrite)
    end
    return nothing
end

"""
    function compute_vector_of_type_per_metacell_by_cells!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_type_per_metacell`](@ref) by using the type of the cells grouped into each metacell. The
most frequent ("mode") of the type is used for each metacell. This method is used when cells are annotated with types
(typically when importing single-cell data with type annotations).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), cell_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_type_per_cell(RequiredInput),
        vector_of_type_per_metacell(CreatedOutput),
    ],
) function compute_vector_of_type_per_metacell_by_cells!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_type_per_metacell = daf["@ cell : type / metacell =@ >> Mode"]
    @barrier daf::DafWriter begin
        set_vector!(daf, "metacell", "type", stored_type_per_metacell.array; overwrite)
    end
    return nothing
end

"""
    compute_matrix_of_correlation_per_gene_per_gene_of_subset_of_metacells!(
        daf::DafWriter;
        metacells_subset::Union{QueryString, BitVector, AbstractVector{Bool}},
        matrix_name::AbstractString,
        overwrite::Bool = false,
    )::Nothing

Correlate the marker genes by their log expression across a subset of the metacells (all of them when `metacells_subset`
is `nothing`). The subset can be either an explicit mask or a query that masks the `metacell` axis. The result is stored
in a per-gene-per-gene `matrix_name`.
"""
@logged :mc_ops @computation Contract(;
    is_relaxed = true,
    axes = [metacell_axis(RequiredInput), gene_axis(RequiredInput)],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
    ],
) function compute_matrix_of_correlation_per_gene_per_gene_of_subset_of_metacells!(
    daf::DafWriter;
    metacells_subset::Maybe{Union{QueryString, BitVector, AbstractVector{Bool}}} = nothing,
    matrix_name::AbstractString,
    overwrite::Bool = false,
)::Nothing
    indices_of_subset_metacells = if metacells_subset === nothing
        1:axis_length(daf, "metacell")
    elseif metacells_subset isa QueryString
        @assert is_axis_query(metacells_subset)
        @assert query_axis_name(metacells_subset) == "metacell"
        axis_indices(daf, "metacell", get_query(daf, metacells_subset)::AbstractVector{<:AbstractString})
    else
        findall(metacells_subset)
    end

    n_genes = axis_length(daf, "gene")
    stored_log_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "log_linear_fraction")
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")

    @barrier daf::DafWriter begin
        log_fraction_per_metacell_per_gene = plain_array(stored_log_fraction_per_metacell_per_gene)
        indices_of_markers = findall(plain_array(stored_is_marker_per_gene))
        correlation_between_marker_genes = zero_cor_between_matrix_columns(
            view(log_fraction_per_metacell_per_gene, indices_of_subset_metacells, indices_of_markers),
        )
        correlation_between_genes = embed_dense_matrix_in_sparse_matrix(
            correlation_between_marker_genes;
            rows_indices = indices_of_markers,
            n_rows = n_genes,
            columns_indices = indices_of_markers,
            n_columns = n_genes,
        )
        set_matrix!(daf, "gene", "gene", matrix_name, correlation_between_genes; overwrite)
    end
    return nothing
end

"""
    compute_matrix_of_correlation_between_markers_per_gene_per_gene!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_correlation_between_markers_per_gene_per_gene`](@ref) - the correlation between the log
expression of pairs of marker genes across all the metacells.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), gene_axis(RequiredInput)],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_correlation_between_markers_per_gene_per_gene(CreatedOutput),
    ],
) function compute_matrix_of_correlation_between_markers_per_gene_per_gene!(
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    compute_matrix_of_correlation_per_gene_per_gene_of_subset_of_metacells!(
        daf;
        matrix_name = "correlation_between_markers",
        overwrite,
    )
    return nothing
end

# An explicit initial embedding for `UMAP.fit`, instead of its spectral initialization.
struct PriorInitialization <: UMAP.AbstractInitialization
    position_per_point::Vector{Vector{Float32}}
end

# `UMAP.optimize_embedding!` mutates the embedding in place, so hand it a copy of the prior positions.
function UMAP.initialize_embedding(
    ::AbstractMatrix{T},
    ::UMAP._EuclideanManifold{N},
    initialization::PriorInitialization,
)::Vector{Vector{T}} where {T, N}
    @assert length(first(initialization.position_per_point)) == N
    return Vector{T}[T.(position) for position in initialization.position_per_point]
end

# The initial 2D position of each metacell of `daf` - the mean position of the `prev_daf` metacells of its cells. A
# metacell all of whose cells were outliers in `prev_daf` has no position to inherit, and is placed at the origin with a
# slight random offset (as `UMAP` itself does) so such metacells do not coincide.
Base.@nospecializeinfer function compute_prior_position_per_metacell(;
    @nospecialize(daf::DafReader),
    @nospecialize(prev_daf::DafReader),
    rng::AbstractRNG,
)::Vector{Vector{Float32}}
    n_metacells = axis_length(daf, "metacell")

    stored_umap_x_per_prev_metacell = get_vector(prev_daf, "metacell", "umap_x")
    stored_umap_y_per_prev_metacell = get_vector(prev_daf, "metacell", "umap_y")
    stored_prev_metacell_index_per_cell = get_query(prev_daf, "@ cell : metacell ?? 0 : index")

    stored_metacell_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : index")

    sum_x_per_metacell = zeros(Float64, n_metacells)
    sum_y_per_metacell = zeros(Float64, n_metacells)
    n_positioned_cells_per_metacell = zeros(Int, n_metacells)
    @barrier begin
        sum_prev_positions_per_metacell!(;
            sum_x_per_metacell,
            sum_y_per_metacell,
            n_positioned_cells_per_metacell,
            metacell_index_per_cell = stored_metacell_index_per_cell.array,
            prev_metacell_index_per_cell = stored_prev_metacell_index_per_cell.array,
            umap_x_per_prev_metacell = plain_array(stored_umap_x_per_prev_metacell),
            umap_y_per_prev_metacell = plain_array(stored_umap_y_per_prev_metacell),
        )
    end

    n_unpositioned_metacells = count(==(0), n_positioned_cells_per_metacell)
    if n_unpositioned_metacells > 0
        @debug "Metacells with no previous position: $(n_unpositioned_metacells)" _group = :mcs_results  # UNTESTED
    end

    position_per_metacell = Vector{Vector{Float32}}(undef, n_metacells)
    for metacell_index in 1:n_metacells
        n_cells = n_positioned_cells_per_metacell[metacell_index]
        if n_cells > 0
            position_per_metacell[metacell_index] =
                Float32[sum_x_per_metacell[metacell_index] / n_cells, sum_y_per_metacell[metacell_index] / n_cells]
        else
            position_per_metacell[metacell_index] = Float32[randn(rng) / 10000, randn(rng) / 10000]  # UNTESTED
        end
    end

    return position_per_metacell
end

# Add the previous position of each cell's previous metacell into the sums of its metacell, and count the cells with
# both a metacell and a previous metacell.
function sum_prev_positions_per_metacell!(;
    sum_x_per_metacell::AbstractVector{Float64},
    sum_y_per_metacell::AbstractVector{Float64},
    n_positioned_cells_per_metacell::AbstractVector{<:Integer},
    metacell_index_per_cell::AbstractVector{<:Integer},
    prev_metacell_index_per_cell::AbstractVector{<:Integer},
    umap_x_per_prev_metacell::AbstractVector{<:AbstractFloat},
    umap_y_per_prev_metacell::AbstractVector{<:AbstractFloat},
)::Nothing
    for cell_index in eachindex(metacell_index_per_cell)
        metacell_index = metacell_index_per_cell[cell_index]
        prev_metacell_index = prev_metacell_index_per_cell[cell_index]
        if metacell_index == 0 || prev_metacell_index == 0
            continue  # UNTESTED
        end
        sum_x_per_metacell[metacell_index] += umap_x_per_prev_metacell[prev_metacell_index]
        sum_y_per_metacell[metacell_index] += umap_y_per_prev_metacell[prev_metacell_index]
        n_positioned_cells_per_metacell[metacell_index] += 1
    end
    return nothing
end

# The `n_neighbors` nearest neighbors of each metacell of `daf`, taken from the stored
# `knn_euclidean_skeleton_fold_distance`, as a graph `UMAP` can fit from.
Base.@nospecializeinfer function umap_knn_graph(
    @nospecialize(daf::DafReader),
    n_neighbors::Integer,
)::HeapKNNGraph{Int, Float32, UnitRange{Int}, Euclidean}
    knn_distance_per_metacell_per_metacell =
        get_sparse_matrix(daf, "metacell", "metacell", "knn_euclidean_skeleton_fold_distance")
    return @barrier begin
        n_metacells = size(knn_distance_per_metacell_per_metacell, 2)
        n_stored_neighbors = length(nzrange(knn_distance_per_metacell_per_metacell, 1))
        @assert 0 < n_neighbors <= n_stored_neighbors
        neighbor_index_per_stored_neighbor = rowvals(knn_distance_per_metacell_per_metacell)
        distance_per_stored_neighbor = nonzeros(knn_distance_per_metacell_per_metacell)

        neighbor_index_per_neighbor_per_metacell = Matrix{Int}(undef, n_neighbors, n_metacells)
        distance_per_neighbor_per_metacell = Matrix{Float32}(undef, n_neighbors, n_metacells)
        for metacell_index in 1:n_metacells
            stored_neighbor_indices = nzrange(knn_distance_per_metacell_per_metacell, metacell_index)
            @assert length(stored_neighbor_indices) == n_stored_neighbors
            nearest_stored_neighbor_indices = stored_neighbor_indices[partialsortperm(
                view(distance_per_stored_neighbor, stored_neighbor_indices),
                1:n_neighbors,
            )]
            neighbor_index_per_neighbor_per_metacell[:, metacell_index] .=
                neighbor_index_per_stored_neighbor[nearest_stored_neighbor_indices]
            distance_per_neighbor_per_metacell[:, metacell_index] .=
                distance_per_stored_neighbor[nearest_stored_neighbor_indices]
        end

        HeapKNNGraph(
            1:n_metacells,
            Euclidean(),
            neighbor_index_per_neighbor_per_metacell,
            distance_per_neighbor_per_metacell,
        )
    end
end

"""
    function compute_metacells_2d_umap!(
        daf::DafWriter;
        prev_daf::Maybe{DafReader} = nothing,
        min_dist::AbstractFloat = $(DEFAULT.min_dist),
        n_neighbors::Integer = $(DEFAULT.n_neighbors),
        rng::AbstractRNG = default_rng(),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_umap_x_per_metacell`](@ref) and [`vector_of_umap_y_per_metacell`](@ref) by computing a 2D
UMAP projection from the `n_neighbors` nearest neighbors of each metacell in
[`matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell`](@ref). The `n_neighbors` must not be more
than the number of neighbors stored there.

If `prev_daf` (the previous round's repository over the same cells) is given, the projection is seeded with each
metacell's mean position of the `prev_daf` metacells of its cells, instead of UMAP's spectral initialization, so
successive rounds produce comparable layouts. A metacell all of whose cells were outliers in `prev_daf` has no position
to inherit, and is placed at the origin with a slight random offset. The seeded projection is optimized for half as
many epochs, since the seed already places the metacells. This requires [`vector_of_metacell_per_cell`](@ref) in `daf`,
and [`vector_of_metacell_per_cell`](@ref), [`vector_of_umap_x_per_metacell`](@ref) and
[`vector_of_umap_y_per_metacell`](@ref) in `prev_daf`.

# Metacells

$(CONTRACT1)

# Previous Metacells

Only if `prev_daf` is given.

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput), cell_axis(OptionalInput)],
    data = [
        matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell(RequiredInput),
        vector_of_metacell_per_cell(OptionalInput),
        vector_of_umap_x_per_metacell(CreatedOutput),
        vector_of_umap_y_per_metacell(CreatedOutput),
    ],
) Contract(;
    name = "prev_daf",
    axes = [metacell_axis(RequiredInput), cell_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_umap_x_per_metacell(RequiredInput),
        vector_of_umap_y_per_metacell(RequiredInput),
    ],
) function compute_metacells_2d_umap!(
    daf::DafWriter;
    prev_daf::Maybe{DafReader} = nothing,
    min_dist::AbstractFloat = 0.5,
    n_neighbors::Integer = 15,
    rng::AbstractRNG = default_rng(),
    overwrite::Bool = false,
)::Nothing
    knn_graph = umap_knn_graph(daf, n_neighbors)
    options = (; metric = :precomputed, min_dist, n_neighbors)
    result = with_global_rng(rng) do  # NOJET
        if prev_daf === nothing
            return UMAP.fit(knn_graph, 2; options...)
        else
            init = PriorInitialization(compute_prior_position_per_metacell(; daf, prev_daf, rng))
            return UMAP.fit(knn_graph, 2; options..., init, n_epochs = 200)
        end
    end
    @barrier daf::DafWriter begin
        set_vector!(daf, "metacell", "umap_x", Float32[point[1] for point in result.embedding]; overwrite)
        set_vector!(daf, "metacell", "umap_y", Float32[point[2] for point in result.embedding]; overwrite)
    end
    return nothing
end

"""
    function compute_metacells_3d_umap!(
        daf::DafWriter;
        min_dist::AbstractFloat = $(DEFAULT.min_dist),
        n_neighbors::Integer = $(DEFAULT.n_neighbors),
        rng::AbstractRNG = default_rng(),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_umap_u_per_metacell`](@ref), [`vector_of_umap_v_per_metacell`](@ref) and
[`vector_of_umap_w_per_metacell`](@ref) by computing a 3D UMAP projection from the `n_neighbors` nearest neighbors of
each metacell in [`matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell`](@ref). The `n_neighbors`
must not be more than the number of neighbors stored there.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [metacell_axis(RequiredInput)],
    data = [
        matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell(RequiredInput),
        vector_of_umap_u_per_metacell(CreatedOutput),
        vector_of_umap_v_per_metacell(CreatedOutput),
        vector_of_umap_w_per_metacell(CreatedOutput),
    ],
) function compute_metacells_3d_umap!(  # NOT COMPILED
    daf::DafWriter;
    min_dist::AbstractFloat = 0.5,
    n_neighbors::Integer = 15,
    rng::AbstractRNG = default_rng(),
    overwrite::Bool = false,
)::Nothing
    knn_graph = umap_knn_graph(daf, n_neighbors)
    result = with_global_rng(rng) do
        return UMAP.fit(knn_graph, 3; metric = :precomputed, min_dist, n_neighbors)
    end
    @barrier daf::DafWriter begin
        set_vector!(daf, "metacell", "umap_u", Float32[point[1] for point in result.embedding]; overwrite)
        set_vector!(daf, "metacell", "umap_v", Float32[point[2] for point in result.embedding]; overwrite)
        set_vector!(daf, "metacell", "umap_w", Float32[point[3] for point in result.embedding]; overwrite)
    end
    return nothing
end

end  # module
