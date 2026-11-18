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
using LoopVectorization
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
import Random.default_rng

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
) function compute_vector_of_n_cells_per_metacell!(  # UNTESTED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    n_cells_per_metacell = daf["@ cell / metacell =@ >> Count"].array
    set_vector!(daf, "metacell", "n_cells", n_cells_per_metacell; overwrite)
    @debug "Mean cells in metacell: $(mean(n_cells_per_metacell))" _group = :mcs_results
    return nothing
end

"""
    function compute_matrix_of_UMIs_per_gene_per_metacell!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`matrix_of_UMIs_per_gene_per_metacell`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [cell_axis(RequiredInput), gene_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(CreatedOutput),
    ],
) function compute_matrix_of_UMIs_per_gene_per_metacell!(  # UNTESTED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    UMIs_per_gene_per_metacell = daf["@ gene @ cell :: UMIs |/ metacell =@ >| Sum type UInt32"].array
    set_matrix!(daf, "gene", "metacell", "UMIs", bestify(UMIs_per_gene_per_metacell); overwrite)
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
) function compute_vector_of_total_UMIs_per_metacell!(  # UNTESTED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    total_UMIs_per_metacell = daf["@ metacell @ gene [ ! is_excluded ] :: UMIs >| Sum"].array
    set_vector!(daf, "metacell", "total_UMIs", total_UMIs_per_metacell; overwrite)
    @debug "Mean UMIs in metacell: $(mean(total_UMIs_per_metacell))" _group = :mcs_results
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
) function compute_matrix_of_linear_fraction_per_gene_per_metacell!(  # UNTESTED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    n_genes = axis_length(daf, "gene")
    n_metacells = axis_length(daf, "metacell")

    indices_of_included_genes = get_query(daf, "@ gene [ ! is_excluded ] : index").array
    UMIs_per_metacell_per_included_gene = plain_array(daf["@ metacell @ gene [ ! is_excluded ] :: UMIs"])
    total_UMIs_per_metacell = plain_array(get_vector(daf, "metacell", "total_UMIs"))

    linear_fraction_per_metacell_per_gene = zeros(Float32, n_metacells, n_genes)
    @. linear_fraction_per_metacell_per_gene[:, indices_of_included_genes] =
        UMIs_per_metacell_per_included_gene / total_UMIs_per_metacell

    set_matrix!(daf, "metacell", "gene", "linear_fraction", bestify(linear_fraction_per_metacell_per_gene); overwrite)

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
) function compute_matrix_of_log_linear_fraction_per_gene_per_metacell!(  # UNTESTED
    daf::DafWriter;
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "linear_fraction")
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
    return nothing
end

# Each gene's column is read once, filled into a dense buffer, and its log written into the gene's output column.
function fill_log_linear_fraction_per_metacell_per_gene!(;  # UNTESTED
    log_fraction_per_metacell_per_gene::AbstractMatrix{Float32},
    fraction_per_metacell_per_gene::AbstractMatrix{F},
    gene_fraction_regularization::Float32,
)::Nothing where {F <: AbstractFloat}
    @check_turbo_matrix(log_fraction_per_metacell_per_gene)
    n_metacells, n_genes = size(log_fraction_per_metacell_per_gene)
    fraction_per_metacell_per_worker = undef_vectors_per_worker(F, n_metacells, max_worker_id(n_genes))
    parallel_foreach_column_wo_rng(
        fraction_per_metacell_per_gene;
        name = "log_linear_fraction_per_gene_per_metacell",
        progress = DebugProgress(n_genes; group = :mcs_loops, desc = "log_linear_fraction_per_gene_per_metacell"),
        progress_chunk = 100,
    ) do position, gene_index, fraction_per_metacell_column
        fraction_per_metacell = fraction_per_metacell_per_worker[current_worker_id(position, n_genes)]
        fill_dense_column!(fraction_per_metacell, fraction_per_metacell_column)
        @check_turbo_vector(fraction_per_metacell)
        @turbo for metacell_index in 1:n_metacells
            log_fraction_per_metacell_per_gene[metacell_index, gene_index] =
                log2(fraction_per_metacell[metacell_index] + gene_fraction_regularization)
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
function new_log_linear_fraction_per_skeleton_per_metacell(
    daf::DafReader;
    gene_fraction_regularization::AbstractFloat,
)::Matrix{Float32}
    log_linear_fraction_per_skeleton_per_metacell = densify(  # NOJET
        daf["@ gene [ is_skeleton ] @ metacell :: linear_fraction"].array;
        eltype = Float32,
        copy = true,
    )
    regularization = Float32(gene_fraction_regularization)
    log_linear_fraction_per_skeleton_per_metacell .=
        log2.(log_linear_fraction_per_skeleton_per_metacell .+ regularization)
    return log_linear_fraction_per_skeleton_per_metacell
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
    index_per_included_gene = get_query(daf, "@ gene [ is_marker ] : index").array
    n_included_genes = length(index_per_included_gene)

    indices_of_grouped_cells = get_query(daf, "@ cell [ metacell ] : index").array
    @assert issorted(indices_of_grouped_cells; lt = <=)
    n_grouped_cells = length(indices_of_grouped_cells)

    sparse_UMIs_per_cell_per_gene = plain_array(get_matrix(daf, "cell", "gene", "UMIs"))::SparseMatrixCSC
    UMIs_per_metacell_reader_per_worker =
        new_column_reader_per_worker(get_matrix(daf, "metacell", "gene", "UMIs"); n_positions = n_included_genes)

    total_UMIs_per_metacell = plain_array(get_vector(daf, "metacell", "total_UMIs"))
    total_UMIs_per_cell = plain_array(get_vector(daf, "cell", "total_UMIs"))
    total_UMIs_per_grouped_cell = total_UMIs_per_cell[indices_of_grouped_cells]

    metacell_index_per_grouped_cell = daf["@ cell : metacell ?? : index"].array

    total_punctuated_metacell_UMIs_per_grouped_cell =
        total_UMIs_per_metacell[metacell_index_per_grouped_cell] .- total_UMIs_per_grouped_cell
    @assert all(>(0), total_punctuated_metacell_UMIs_per_grouped_cell)  # Each metacell has other cells.

    correlation_between_cells_and_punctuated_metacells_per_gene = zeros(Float32, n_genes)

    n_workers = max_worker_id(n_included_genes)
    gene_UMIs_per_metacell_per_worker = undef_vectors_per_worker(Float32, length(total_UMIs_per_metacell), n_workers)
    gene_cell_log_fraction_per_grouped_cell_per_worker = undef_vectors_per_worker(Float32, n_grouped_cells, n_workers)
    gene_punctuated_metacell_log_fraction_per_grouped_cell_per_worker =
        undef_vectors_per_worker(Float32, n_grouped_cells, n_workers)

    parallel_loop_wo_rng(
        1:n_included_genes;
        progress = DebugProgress(
            n_included_genes;
            group = :mcs_loops,
            desc = "correlation_between_cells_and_punctuated_metacells_per_gene",
        ),
        progress_chunk = 100,
    ) do included_gene_position
        worker_id = current_worker_id(included_gene_position, n_included_genes)
        gene_index = index_per_included_gene[included_gene_position]

        gene_cell_log_fraction_per_grouped_cell = gene_cell_log_fraction_per_grouped_cell_per_worker[worker_id]
        gene_punctuated_metacell_log_fraction_per_grouped_cell =
            gene_punctuated_metacell_log_fraction_per_grouped_cell_per_worker[worker_id]

        # Gather this gene's cell UMIs (CSC column walk) into the cell buffer; all-zero => correlation 0.
        any_grouped_cell_UMIs = gather_sparse_column_at_sorted_rows!(
            gene_cell_log_fraction_per_grouped_cell,
            sparse_UMIs_per_cell_per_gene,
            gene_index,
            indices_of_grouped_cells,
        )
        if !any_grouped_cell_UMIs
            return nothing
        end

        gene_UMIs_per_metacell = gene_UMIs_per_metacell_per_worker[worker_id]
        fill_dense_column!(
            gene_UMIs_per_metacell,
            read_column(UMIs_per_metacell_reader_per_worker[worker_id], gene_index),
        )

        all_zero_grouped_punctuated_metacell_UMIs = true
        for grouped_cell_position in 1:n_grouped_cells
            metacell_index = metacell_index_per_grouped_cell[grouped_cell_position]
            if gene_UMIs_per_metacell[metacell_index] > gene_cell_log_fraction_per_grouped_cell[grouped_cell_position]
                all_zero_grouped_punctuated_metacell_UMIs = false
                break
            end
        end
        if all_zero_grouped_punctuated_metacell_UMIs
            return nothing  # UNTESTED
        end

        # `gene_cell_log_fraction` holds the gathered cell UMIs; derive the punctuated metacell from the metacell total.
        for grouped_cell_position in 1:n_grouped_cells
            metacell_index = metacell_index_per_grouped_cell[grouped_cell_position]
            gene_punctuated_metacell_log_fraction_per_grouped_cell[grouped_cell_position] =
                gene_UMIs_per_metacell[metacell_index] - gene_cell_log_fraction_per_grouped_cell[grouped_cell_position]
        end
        @check_turbo_vector(gene_cell_log_fraction_per_grouped_cell)
        @check_turbo_vector(total_UMIs_per_grouped_cell)
        @check_turbo_vector(gene_punctuated_metacell_log_fraction_per_grouped_cell)
        @check_turbo_vector(total_punctuated_metacell_UMIs_per_grouped_cell)
        @turbo for grouped_cell_position in 1:n_grouped_cells
            gene_cell_log_fraction_per_grouped_cell[grouped_cell_position] = log2(
                gene_cell_log_fraction_per_grouped_cell[grouped_cell_position] /
                total_UMIs_per_grouped_cell[grouped_cell_position] + gene_fraction_regularization,
            )
            gene_punctuated_metacell_log_fraction_per_grouped_cell[grouped_cell_position] = log2(
                gene_punctuated_metacell_log_fraction_per_grouped_cell[grouped_cell_position] /
                total_punctuated_metacell_UMIs_per_grouped_cell[grouped_cell_position] +
                gene_fraction_regularization,
            )
        end

        correlation_between_cells_and_punctuated_metacells_per_gene[gene_index] = zero_cor_between_vectors(
            gene_cell_log_fraction_per_grouped_cell,
            gene_punctuated_metacell_log_fraction_per_grouped_cell,
        )

        return nothing
    end

    set_vector!(
        daf,
        "gene",
        "correlation_between_cells_and_punctuated_metacells",
        correlation_between_cells_and_punctuated_metacells_per_gene;
        overwrite,
    )

    is_pertinent_marker_per_gene =
        plain_array(get_vector(daf, "gene", "is_marker")) .& .!plain_array(get_vector(daf, "gene", "is_lateral"))
    @debug (
        "Mean correlation of pertinent marker genes between cells and their punctuated metacells: " *
        "$(mean(correlation_between_cells_and_punctuated_metacells_per_gene[is_pertinent_marker_per_gene]))"
    ) _group = :mcs_results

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
    index_per_included_gene = get_query(daf, "@ gene [ is_marker ] : index").array
    n_included_genes = length(index_per_included_gene)

    # The cells which were projected onto some metacell; one which was not is correlated with nothing.
    projected_metacell_per_cell = plain_array(get_vector(daf, "cell", "projected_metacell"))
    metacell_per_cell = plain_array(get_vector(daf, "cell", "metacell"))
    indices_of_grouped_cells = findall(projected_metacell_per_cell .!= "")
    @assert issorted(indices_of_grouped_cells; lt = <=)
    n_grouped_cells = length(indices_of_grouped_cells)

    projected_metacell_index_per_grouped_cell =
        axis_indices(daf, "metacell", projected_metacell_per_cell[indices_of_grouped_cells])

    # Where a cell was projected onto the metacell it belongs to, its own UMIs are what have to come out; where it was
    # projected elsewhere, it is not a part of that metacell to begin with.
    is_punctuated_per_grouped_cell =
        metacell_per_cell[indices_of_grouped_cells] .== projected_metacell_per_cell[indices_of_grouped_cells]

    sparse_UMIs_per_cell_per_gene = plain_array(get_matrix(daf, "cell", "gene", "UMIs"))::SparseMatrixCSC
    UMIs_per_metacell_reader_per_worker =
        new_column_reader_per_worker(get_matrix(daf, "metacell", "gene", "UMIs"); n_positions = n_included_genes)

    total_UMIs_per_metacell = plain_array(get_vector(daf, "metacell", "total_UMIs"))
    total_UMIs_per_cell = plain_array(get_vector(daf, "cell", "total_UMIs"))
    total_UMIs_per_grouped_cell = total_UMIs_per_cell[indices_of_grouped_cells]

    total_projected_metacell_UMIs_per_grouped_cell =
        total_UMIs_per_metacell[projected_metacell_index_per_grouped_cell] .-
        total_UMIs_per_grouped_cell .* is_punctuated_per_grouped_cell
    @assert all(>(0), total_projected_metacell_UMIs_per_grouped_cell)  # Each metacell has other cells.

    correlation_between_cells_and_projected_punctuated_metacells_per_gene = zeros(Float32, n_genes)

    n_workers = max_worker_id(n_included_genes)
    gene_UMIs_per_metacell_per_worker = undef_vectors_per_worker(Float32, length(total_UMIs_per_metacell), n_workers)
    gene_cell_log_fraction_per_grouped_cell_per_worker = undef_vectors_per_worker(Float32, n_grouped_cells, n_workers)
    gene_projected_metacell_log_fraction_per_grouped_cell_per_worker =
        undef_vectors_per_worker(Float32, n_grouped_cells, n_workers)

    parallel_loop_wo_rng(
        1:n_included_genes;
        progress = DebugProgress(
            n_included_genes;
            group = :mcs_loops,
            desc = "correlation_between_cells_and_projected_punctuated_metacells_per_gene",
        ),
        progress_chunk = 100,
    ) do included_gene_position
        worker_id = current_worker_id(included_gene_position, n_included_genes)
        gene_index = index_per_included_gene[included_gene_position]

        gene_cell_log_fraction_per_grouped_cell = gene_cell_log_fraction_per_grouped_cell_per_worker[worker_id]
        gene_projected_metacell_log_fraction_per_grouped_cell =
            gene_projected_metacell_log_fraction_per_grouped_cell_per_worker[worker_id]

        # Gather this gene's cell UMIs (CSC column walk) into the cell buffer; all-zero => correlation 0.
        any_grouped_cell_UMIs = gather_sparse_column_at_sorted_rows!(
            gene_cell_log_fraction_per_grouped_cell,
            sparse_UMIs_per_cell_per_gene,
            gene_index,
            indices_of_grouped_cells,
        )
        if !any_grouped_cell_UMIs
            return nothing
        end

        gene_UMIs_per_metacell = gene_UMIs_per_metacell_per_worker[worker_id]
        fill_dense_column!(
            gene_UMIs_per_metacell,
            read_column(UMIs_per_metacell_reader_per_worker[worker_id], gene_index),
        )

        # `gene_cell_log_fraction` holds the gathered cell UMIs; derive the projected metacell from its total, taking
        # the cell out of it only where the cell is a part of it.
        all_zero_grouped_projected_metacell_UMIs = true
        for grouped_cell_position in 1:n_grouped_cells
            metacell_index = projected_metacell_index_per_grouped_cell[grouped_cell_position]
            metacell_UMIs = gene_UMIs_per_metacell[metacell_index]
            if is_punctuated_per_grouped_cell[grouped_cell_position]
                metacell_UMIs -= gene_cell_log_fraction_per_grouped_cell[grouped_cell_position]
            end
            gene_projected_metacell_log_fraction_per_grouped_cell[grouped_cell_position] = metacell_UMIs
            if metacell_UMIs > 0
                all_zero_grouped_projected_metacell_UMIs = false
            end
        end
        if all_zero_grouped_projected_metacell_UMIs
            return nothing
        end

        @check_turbo_vector(gene_cell_log_fraction_per_grouped_cell)
        @check_turbo_vector(total_UMIs_per_grouped_cell)
        @check_turbo_vector(gene_projected_metacell_log_fraction_per_grouped_cell)
        @check_turbo_vector(total_projected_metacell_UMIs_per_grouped_cell)
        @turbo for grouped_cell_position in 1:n_grouped_cells
            gene_cell_log_fraction_per_grouped_cell[grouped_cell_position] = log2(
                gene_cell_log_fraction_per_grouped_cell[grouped_cell_position] /
                total_UMIs_per_grouped_cell[grouped_cell_position] + gene_fraction_regularization,
            )
            gene_projected_metacell_log_fraction_per_grouped_cell[grouped_cell_position] = log2(
                gene_projected_metacell_log_fraction_per_grouped_cell[grouped_cell_position] /
                total_projected_metacell_UMIs_per_grouped_cell[grouped_cell_position] +
                gene_fraction_regularization,
            )
        end

        correlation_between_cells_and_projected_punctuated_metacells_per_gene[gene_index] = zero_cor_between_vectors(
            gene_cell_log_fraction_per_grouped_cell,
            gene_projected_metacell_log_fraction_per_grouped_cell,
        )

        return nothing
    end

    set_vector!(
        daf,
        "gene",
        "correlation_between_cells_and_projected_punctuated_metacells",
        correlation_between_cells_and_projected_punctuated_metacells_per_gene;
        overwrite,
    )

    is_pertinent_marker_per_gene =
        plain_array(get_vector(daf, "gene", "is_marker")) .& .!plain_array(get_vector(daf, "gene", "is_lateral"))
    @debug (
        "Mean correlation of pertinent marker genes between cells and their projected punctuated metacells: " *
        "$(mean(correlation_between_cells_and_projected_punctuated_metacells_per_gene[is_pertinent_marker_per_gene]))"
    ) _group = :mcs_results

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
) function compute_vector_of_type_per_cell_by_metacells!(  # UNTESTED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    type_per_cell = daf["@ cell : metacell ?? '' : type"].array
    set_vector!(daf, "cell", "type", type_per_cell; overwrite)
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
) function compute_vector_of_type_per_metacell_by_cells!(  # UNTESTED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    type_per_metacell = daf["@ cell : type / metacell =@ >> Mode"].array
    set_vector!(daf, "metacell", "type", type_per_metacell; overwrite)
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
) function compute_matrix_of_correlation_per_gene_per_gene_of_subset_of_metacells!(  # UNTESTED
    daf::DafWriter;
    metacells_subset::Maybe{Union{QueryString, BitVector, AbstractVector{Bool}}} = nothing,
    matrix_name::AbstractString,
    overwrite::Bool = false,
)::Nothing
    indices_of_subset_metacells = if metacells_subset === nothing
        1:axis_length(daf, "metacell")
    else
        if metacells_subset isa QueryString
            @assert is_axis_query(metacells_subset)
            @assert query_axis_name(metacells_subset) == "metacell"
            metacells_subset = get_query(daf, metacells_subset)
        end
        findall(metacells_subset)
    end

    n_genes = axis_length(daf, "gene")
    log_fraction_per_metacell_per_gene = plain_array(get_matrix(daf, "metacell", "gene", "log_linear_fraction"))
    is_marker_per_gene = plain_array(get_vector(daf, "gene", "is_marker"))
    indices_of_markers = findall(is_marker_per_gene)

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
) function compute_matrix_of_correlation_between_markers_per_gene_per_gene!(  # UNTESTED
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
    position_per_point::AbstractVector{<:AbstractVector{<:AbstractFloat}}
end

# `UMAP.optimize_embedding!` mutates the embedding in place, so hand it a copy of the prior positions.
function UMAP.initialize_embedding(  # UNTESTED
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
function compute_prior_position_per_metacell(;  # UNTESTED
    daf::DafReader,
    prev_daf::DafReader,
    rng::AbstractRNG,
)::Vector{Vector{Float32}}
    n_metacells = axis_length(daf, "metacell")

    umap_x_per_prev_metacell = plain_array(get_vector(prev_daf, "metacell", "umap_x"))
    umap_y_per_prev_metacell = plain_array(get_vector(prev_daf, "metacell", "umap_y"))
    prev_metacell_index_per_cell = get_query(prev_daf, "@ cell : metacell ?? 0 : index").array

    metacell_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : index").array

    sum_x_per_metacell = zeros(Float64, n_metacells)
    sum_y_per_metacell = zeros(Float64, n_metacells)
    n_positioned_cells_per_metacell = zeros(Int, n_metacells)
    sum_prev_positions_per_metacell!(;
        sum_x_per_metacell,
        sum_y_per_metacell,
        n_positioned_cells_per_metacell,
        metacell_index_per_cell,
        prev_metacell_index_per_cell,
        umap_x_per_prev_metacell,
        umap_y_per_prev_metacell,
    )

    n_unpositioned_metacells = count(==(0), n_positioned_cells_per_metacell)
    if n_unpositioned_metacells > 0
        @debug "Metacells with no previous position: $(n_unpositioned_metacells)" _group = :mcs_results
    end

    position_per_metacell = Vector{Vector{Float32}}(undef, n_metacells)
    for metacell_index in 1:n_metacells
        n_cells = n_positioned_cells_per_metacell[metacell_index]
        if n_cells > 0
            position_per_metacell[metacell_index] =
                Float32[sum_x_per_metacell[metacell_index] / n_cells, sum_y_per_metacell[metacell_index] / n_cells]
        else
            position_per_metacell[metacell_index] = Float32[randn(rng) / 10000, randn(rng) / 10000]
        end
    end

    return position_per_metacell
end

# Add the previous position of each cell's previous metacell into the sums of its metacell, and count the cells with
# both a metacell and a previous metacell.
function sum_prev_positions_per_metacell!(;  # UNTESTED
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
            continue
        end
        sum_x_per_metacell[metacell_index] += umap_x_per_prev_metacell[prev_metacell_index]
        sum_y_per_metacell[metacell_index] += umap_y_per_prev_metacell[prev_metacell_index]
        n_positioned_cells_per_metacell[metacell_index] += 1
    end
    return nothing
end

# The `n_neighbors` nearest neighbors of each metacell of `daf`, taken from the stored
# `knn_euclidean_skeleton_fold_distance`, as a graph `UMAP` can fit from.
function umap_knn_graph(daf::DafReader, n_neighbors::Integer)::UMAP.NND.HeapKNNGraph  # UNTESTED
    knn_distance_per_metacell_per_metacell =
        plain_array(get_matrix(daf, "metacell", "metacell", "knn_euclidean_skeleton_fold_distance"))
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
        nearest_stored_neighbor_indices = stored_neighbor_indices[partialsortperm(  # NOJET
            view(distance_per_stored_neighbor, stored_neighbor_indices),
            1:n_neighbors,
        )]
        neighbor_index_per_neighbor_per_metacell[:, metacell_index] .=
            neighbor_index_per_stored_neighbor[nearest_stored_neighbor_indices]
        distance_per_neighbor_per_metacell[:, metacell_index] .=
            distance_per_stored_neighbor[nearest_stored_neighbor_indices]
    end

    return UMAP.NND.HeapKNNGraph(
        1:n_metacells,
        Euclidean(),
        neighbor_index_per_neighbor_per_metacell,
        distance_per_neighbor_per_metacell,
    )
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
) function compute_metacells_2d_umap!(  # UNTESTED
    daf::DafWriter;
    prev_daf::Maybe{DafReader} = nothing,
    min_dist::AbstractFloat = 0.5,
    n_neighbors::Integer = 15,
    rng::AbstractRNG = default_rng(),
    overwrite::Bool = false,
)::Nothing
    knn_graph = umap_knn_graph(daf, n_neighbors)
    result = with_global_rng(rng) do
        if prev_daf === nothing
            return UMAP.fit(knn_graph, 2; metric = :precomputed, min_dist, n_neighbors)
        else
            init = PriorInitialization(compute_prior_position_per_metacell(; daf, prev_daf, rng))
            return UMAP.fit(knn_graph, 2; metric = :precomputed, min_dist, n_neighbors, init, n_epochs = 200)
        end
    end
    set_vector!(daf, "metacell", "umap_x", Float32[point[1] for point in result.embedding]; overwrite)
    set_vector!(daf, "metacell", "umap_y", Float32[point[2] for point in result.embedding]; overwrite)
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
) function compute_metacells_3d_umap!(  # UNTESTED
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
    set_vector!(daf, "metacell", "umap_u", Float32[point[1] for point in result.embedding]; overwrite)
    set_vector!(daf, "metacell", "umap_v", Float32[point[2] for point in result.embedding]; overwrite)
    set_vector!(daf, "metacell", "umap_w", Float32[point[3] for point in result.embedding]; overwrite)
    return nothing
end

end  # module
