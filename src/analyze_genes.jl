"""
Do simple per-gene analysis.
"""
module AnalyzeGenes

export compute_gene_report
export compute_skeleton_report
export compute_vector_of_is_correlated_with_skeleton_per_gene!
export compute_vector_of_is_marker_per_gene!
export compute_vector_of_is_skeleton_per_gene!
export compute_vector_of_marker_rank_per_gene!
export fetch_gmara_vector_of_is_regulator_per_gene!
export fetch_gmara_vector_of_is_transcription_factor_per_gene!
export rank_variables

using Base.Threads
using DataAxesFormats
using DataFrames
using LinearAlgebra
using TanayLabUtilities
using StatsBase
using Random

using ..AnalyzeMetacells
using ..Contracts
using ..Defaults
using ..Gmara

import ..AnalyzeCells.fill_dense_column!
import Random.default_rng

# Needed because of JET:
import Metacells.Contracts.base_block_axis
import Metacells.Contracts.gene_axis
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_metacell
import Metacells.Contracts.matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block
import Metacells.Contracts.matrix_of_correlation_between_markers_per_gene_per_gene
import Metacells.Contracts.matrix_of_linear_fraction_per_gene_per_metacell
import Metacells.Contracts.matrix_of_log_linear_fraction_per_gene_per_metacell
import Metacells.Contracts.matrix_of_mean_shared_module_fraction_in_base_neighborhood_cells_at_degraded_base_blocks_per_regulator_per_gene
import Metacells.Contracts.matrix_of_mean_shared_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_regulator_per_gene
import Metacells.Contracts.metacell_axis
import Metacells.Contracts.vector_of_is_correlated_with_skeleton_per_gene
import Metacells.Contracts.vector_of_is_excluded_per_gene
import Metacells.Contracts.vector_of_is_forbidden_per_gene
import Metacells.Contracts.vector_of_is_lateral_per_gene
import Metacells.Contracts.vector_of_is_marker_per_gene
import Metacells.Contracts.vector_of_is_regulator_per_gene
import Metacells.Contracts.vector_of_is_skeleton_per_gene
import Metacells.Contracts.vector_of_is_transcription_factor_per_gene
import Metacells.Contracts.vector_of_marker_rank_per_gene
import Metacells.Contracts.vector_of_mean_no_module_fraction_in_base_neighborhood_cells_at_degraded_base_blocks_per_gene
import Metacells.Contracts.vector_of_mean_no_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_gene
import Metacells.Contracts.vector_of_total_UMIs_per_metacell

"""
    function compute_vector_of_is_marker_per_gene!(
        daf::DafWriter;
        min_marker_gene_max_fraction::AbstractFloat = $(DEFAULT.min_marker_gene_max_fraction),
        min_marker_gene_range_fold::Real = $(DEFAULT.min_marker_gene_range_fold),
        min_marker_quantile::Real = $(DEFAULT.min_marker_quantile),
        min_significant_gene_UMIs::Integer = $(DEFAULT.min_significant_gene_UMIs),
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set `vector_of_is_marker_per_gene`. Such genes:

  - Are not excluded, and
  - Have a maximal gene expression level of at least `min_marker_gene_max_fraction`, and
  - Have a range of expression of at least `min_marker_gene_range_fold` between the maximal and minimal
    (log base 2) of the expression level. For the minimal expression, we take the `min_marker_quantile`
    of the expression levels in the population. As usual, we only consider the fold factor of a metacell if it is
    based on at least `min_significant_gene_UMIs`, counting the metacell UMIs of the gene plus the minimal expression
    normalized to the metacell size.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_gene(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_metacell(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        vector_of_is_marker_per_gene(CreatedOutput),
    ],
) function compute_vector_of_is_marker_per_gene!(
    daf::DafWriter;
    min_marker_gene_max_fraction::AbstractFloat = 1e-4,
    min_marker_gene_range_fold::Real = 2,
    min_marker_quantile::Real = 0,
    min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    n_genes = axis_length(daf, "gene")
    n_metacells = axis_length(daf, "metacell")
    stored_is_excluded_per_gene = get_vector(daf, "gene", "is_excluded")
    @barrier daf::DafWriter begin
        indices_of_included_genes = findall(.!plain_array(stored_is_excluded_per_gene))
        is_marker_per_region_per_included_gene = compute_is_marker_per_region_per_gene(
            daf;
            indices_of_genes = indices_of_included_genes,
            indices_of_metacells_per_region = [1:n_metacells],
            progress_desc = "is_marker_per_gene",
            min_marker_gene_max_fraction,
            min_marker_gene_range_fold,
            min_marker_quantile,
            min_significant_gene_UMIs,
            gene_fraction_regularization,
        )
        is_marker_per_gene = zeros(Bool, n_genes)
        is_marker_per_gene[indices_of_included_genes] .= vec(is_marker_per_region_per_included_gene)

        set_vector!(daf, "gene", "is_marker", is_marker_per_gene; overwrite)
        @debug "Marker genes: $(sum(is_marker_per_gene))" _group = :mcs_results
    end

    return nothing
end

# Whether each of the genes (given by their indices) is a marker in each region of metacells, by the criteria of
# `compute_vector_of_is_marker_per_gene!`. The result has a row per region and a column per gene.
Base.@nospecializeinfer function compute_is_marker_per_region_per_gene(
    @nospecialize(daf::DafReader);
    indices_of_genes::AbstractVector{<:Integer},
    indices_of_metacells_per_region::AbstractVector{<:AbstractVector{<:Integer}},
    progress_desc::AbstractString,
    min_marker_gene_max_fraction::AbstractFloat,
    min_marker_gene_range_fold::Real,
    min_marker_quantile::Real,
    min_significant_gene_UMIs::Integer,
    gene_fraction_regularization::AbstractFloat,
)::Matrix{Bool}
    stored_total_UMIs_per_metacell = get_vector(daf, "metacell", "total_UMIs")
    stored_UMIs_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "UMIs")
    stored_linear_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "linear_fraction")
    stored_log_linear_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "log_linear_fraction")
    return @barrier begin
        compute_is_marker_per_region_per_gene(;
            indices_of_genes,
            indices_of_metacells_per_region,
            total_UMIs_per_metacell = plain_array(stored_total_UMIs_per_metacell),
            UMIs_per_metacell_per_gene = stored_UMIs_per_metacell_per_gene,
            linear_fraction_per_metacell_per_gene = stored_linear_fraction_per_metacell_per_gene,
            log_linear_fraction_per_metacell_per_gene = stored_log_linear_fraction_per_metacell_per_gene,
            progress_desc,
            min_marker_gene_max_fraction,
            min_marker_gene_range_fold,
            min_marker_quantile,
            min_significant_gene_UMIs,
            gene_fraction_regularization,
        )
    end
end

# The same, for the genes (given by their column indices) of the given (metacell, gene) matrices.
function compute_is_marker_per_region_per_gene(;
    indices_of_genes::AbstractVector{<:Integer},
    indices_of_metacells_per_region::AbstractVector{<:AbstractVector{<:Integer}},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    UMIs_per_metacell_per_gene::AbstractMatrix{<:Integer},
    linear_fraction_per_metacell_per_gene::AbstractMatrix{<:AbstractFloat},
    log_linear_fraction_per_metacell_per_gene::AbstractMatrix{<:AbstractFloat},
    progress_desc::AbstractString,
    min_marker_gene_max_fraction::AbstractFloat,
    min_marker_gene_range_fold::Real,
    min_marker_quantile::Real,
    min_significant_gene_UMIs::Integer,
    gene_fraction_regularization::AbstractFloat,
)::Matrix{Bool}
    @assert min_marker_gene_range_fold >= 0
    @assert 0 <= min_marker_gene_max_fraction <= 1
    @assert 0 <= min_marker_quantile < 1
    @assert min_significant_gene_UMIs >= 0
    @assert gene_fraction_regularization > 0

    is_marker_per_region_per_gene =
        Matrix{Bool}(undef, length(indices_of_metacells_per_region), length(indices_of_genes))
    fill_is_marker_per_region_per_gene!(;
        is_marker_per_region_per_gene,
        indices_of_genes,
        indices_of_metacells_per_region,
        total_UMIs_per_metacell,
        UMIs_per_metacell_per_gene,
        linear_fraction_per_metacell_per_gene,
        log_linear_fraction_per_metacell_per_gene,
        progress_desc,
        min_marker_gene_max_fraction,
        min_marker_gene_range_fold,
        min_marker_quantile,
        min_significant_gene_UMIs,
        gene_fraction_regularization = Float32(gene_fraction_regularization),
    )
    return is_marker_per_region_per_gene
end

# Each gene's columns are read once, and the gene is then tested in each region.
function fill_is_marker_per_region_per_gene!(;
    is_marker_per_region_per_gene::AbstractMatrix{Bool},
    indices_of_genes::AbstractVector{<:Integer},
    indices_of_metacells_per_region::AbstractVector{<:AbstractVector{<:Integer}},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    UMIs_per_metacell_per_gene::AbstractMatrix{<:Integer},
    linear_fraction_per_metacell_per_gene::AbstractMatrix{F},
    log_linear_fraction_per_metacell_per_gene::AbstractMatrix{L},
    progress_desc::AbstractString,
    min_marker_gene_max_fraction::AbstractFloat,
    min_marker_gene_range_fold::Real,
    min_marker_quantile::Real,
    min_significant_gene_UMIs::Integer,
    gene_fraction_regularization::Float32,
)::Nothing where {F <: AbstractFloat, L <: AbstractFloat}
    n_metacells = length(total_UMIs_per_metacell)
    n_positions = length(indices_of_genes)
    max_n_region_metacells = maximum(length, indices_of_metacells_per_region)

    n_workers = max_worker_id(n_positions)
    UMIs_per_metacell_per_worker = undef_vectors_per_worker(Float32, n_metacells, n_workers)
    linear_fraction_per_metacell_per_worker = undef_vectors_per_worker(F, n_metacells, n_workers)
    region_log_linear_fraction_per_worker = undef_vectors_per_worker(L, max_n_region_metacells, n_workers)

    with_column_reader_per_worker(
        linear_fraction_per_metacell_per_gene;
        n_positions = n_positions,
        columns = indices_of_genes,
    ) do linear_fraction_reader_per_worker
        with_column_reader_per_worker(
            log_linear_fraction_per_metacell_per_gene;
            n_positions = n_positions,
            columns = indices_of_genes,
        ) do log_linear_fraction_reader_per_worker
            parallel_foreach_column_wo_rng(
                UMIs_per_metacell_per_gene;
                columns = indices_of_genes,
                name = progress_desc,
                progress = DebugProgress(n_positions; group = :mcs_loops, desc = progress_desc),
            ) do position, gene_index, UMIs_per_metacell_column
                worker_id = current_worker_id(position, n_positions)
                UMIs_per_metacell = UMIs_per_metacell_per_worker[worker_id]
                linear_fraction_per_metacell = linear_fraction_per_metacell_per_worker[worker_id]
                fill_dense_column!(UMIs_per_metacell, UMIs_per_metacell_column)
                fill_dense_column!(
                    linear_fraction_per_metacell,
                    read_column(linear_fraction_reader_per_worker[worker_id], gene_index),
                )
                log_linear_fraction_per_metacell =
                    read_column(log_linear_fraction_reader_per_worker[worker_id], gene_index)
                region_log_linear_fraction = region_log_linear_fraction_per_worker[worker_id]
                for (region_index, indices_of_region_metacells) in enumerate(indices_of_metacells_per_region)
                    is_marker_per_region_per_gene[region_index, position] = is_region_marker_gene(;
                        indices_of_region_metacells,
                        total_UMIs_per_metacell,
                        UMIs_per_metacell,
                        linear_fraction_per_metacell,
                        log_linear_fraction_per_metacell,
                        region_log_linear_fraction,
                        min_marker_gene_max_fraction,
                        min_marker_gene_range_fold,
                        min_marker_quantile,
                        min_significant_gene_UMIs,
                        gene_fraction_regularization,
                    )
                end
                return nothing
            end
            return nothing
        end
        return nothing
    end

    return nothing
end

# Whether a gene is a marker in a region, given its values in all the metacells. Its maximal fraction is in the region,
# and so is its range fold, from the `min_marker_quantile` of its log fractions there. An insignificant fold counts as
# zero. The `region_log_linear_fraction` is a buffer, with room for the region's values.
function is_region_marker_gene(;
    indices_of_region_metacells::AbstractVector{<:Integer},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    UMIs_per_metacell::AbstractVector{<:AbstractFloat},
    linear_fraction_per_metacell::AbstractVector{F},
    log_linear_fraction_per_metacell::AbstractVector{L},
    region_log_linear_fraction::AbstractVector{L},
    min_marker_gene_max_fraction::AbstractFloat,
    min_marker_gene_range_fold::Real,
    min_marker_quantile::Real,
    min_significant_gene_UMIs::Integer,
    gene_fraction_regularization::Float32,
)::Bool where {F <: AbstractFloat, L <: AbstractFloat}
    # The `typemin` and the `-Inf32` below only seed maximums (approved); `minimal_log_linear_fraction` asserts the
    # region isn't empty, so both are replaced.
    maximal_fraction = typemin(F)
    for (region_position, metacell_index) in enumerate(indices_of_region_metacells)
        maximal_fraction = max(maximal_fraction, linear_fraction_per_metacell[metacell_index])
        region_log_linear_fraction[region_position] = log_linear_fraction_per_metacell[metacell_index]
    end

    log_minimal_fraction = minimal_log_linear_fraction(
        view(region_log_linear_fraction, 1:length(indices_of_region_metacells)),
        min_marker_quantile,
    )
    minimal_fraction = 2 ^ log_minimal_fraction - gene_fraction_regularization

    max_range_fold = -Inf32
    for metacell_index in indices_of_region_metacells
        range_fold = significant_fold(
            log_linear_fraction_per_metacell[metacell_index],
            log_minimal_fraction,
            UMIs_per_metacell[metacell_index],
            minimal_fraction,
            total_UMIs_per_metacell[metacell_index],
            min_significant_gene_UMIs,
        )
        max_range_fold = Float32(max(max_range_fold, range_fold))
    end

    return maximal_fraction >= min_marker_gene_max_fraction && max_range_fold >= min_marker_gene_range_fold
end

# Whether a fold of a gene in a metacell is based on at least `min_significant_UMIs`, counting the metacell UMIs of the
# gene plus the reference fraction of the metacell's total UMIs. The `muladd` fuses into an FMA, as `@turbo` does. The
# types are `Real` because `@turbo` calls this with SIMD vectors.
@inline function is_significant_UMIs(
    UMIs::Real,
    reference_fraction::Real,
    total_UMIs::Real,
    min_significant_UMIs::Real,
)::Real
    return muladd(reference_fraction, total_UMIs, UMIs) >= min_significant_UMIs
end

# The fold of a gene's log fraction in a metacell relative to a reference log fraction, or zero if it is not based on
# enough UMIs (as in `is_significant_UMIs`). The types are `Real` because `@turbo` calls this with SIMD vectors.
@inline function significant_fold(
    log_fraction::Real,
    reference_log_fraction::Real,
    UMIs::Real,
    reference_fraction::Real,
    total_UMIs::Real,
    min_significant_UMIs::Real,
)::Real
    fold = log_fraction - reference_log_fraction
    return ifelse(is_significant_UMIs(UMIs, reference_fraction, total_UMIs, min_significant_UMIs), fold, zero(fold))
end

# The minimal log linear fraction of a gene in a region, as the `Quantile` (or, if `min_marker_quantile` is zero, the
# `Min`) reduction computes it. This reorders the values.
function minimal_log_linear_fraction(
    log_linear_fraction_per_metacell::AbstractVector{L},
    min_marker_quantile::Real,
)::L where {L <: AbstractFloat}
    @assert !isempty(log_linear_fraction_per_metacell)
    if min_marker_quantile == 0
        minimal_log_linear_fraction = typemax(L)  # Only seeds the minimum (approved).
        for log_linear_fraction in log_linear_fraction_per_metacell
            minimal_log_linear_fraction = min(minimal_log_linear_fraction, log_linear_fraction)
        end
        @assert minimal_log_linear_fraction < typemax(L)
        return minimal_log_linear_fraction
    else
        return L(sparse_quantile!(log_linear_fraction_per_metacell, min_marker_quantile))
    end
end

"""
    function compute_vector_of_is_correlated_with_skeleton_per_gene!(
        daf::DafWriter;
        min_gene_correlation::AbstractFloat = $(DEFAULT.min_gene_correlation),
        min_gene_correlation_quantile::AbstractFloat = $(DEFAULT.min_gene_correlation_quantile),
        genes_correlation_window::Integer = $(DEFAULT.genes_correlation_window),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set `vector_of_is_correlated_with_skeleton_per_gene`. Such genes:

  - Are markers (see [`vector_of_is_marker_per_gene`](@ref).
  - Have a correlation of at least `min_gene_correlation` with some skeleton gene (see
    [`vector_of_is_skeleton_per_gene`](@ref)), OR
  - Have a correlation with a skeleton gene which is in the `min_gene_correlation_quantile` out of the
    `genes_correlation_window` genes with a similar correlation with some skeleton.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput)],
    data = [
        matrix_of_correlation_between_markers_per_gene_per_gene(RequiredInput),
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_skeleton_per_gene(RequiredInput),
        vector_of_is_correlated_with_skeleton_per_gene(CreatedOutput),
    ],
) function compute_vector_of_is_correlated_with_skeleton_per_gene!(
    daf::DafWriter;
    min_gene_correlation::AbstractFloat = 0.60,
    min_gene_correlation_quantile::AbstractFloat = 0.90,
    genes_correlation_window::Integer = 100,
    overwrite::Bool = false,
)::Nothing
    @assert 0 <= min_gene_correlation_quantile < 1
    @assert genes_correlation_window > 0

    n_genes = axis_length(daf, "gene")
    stored_is_skeleton_per_gene = get_vector(daf, "gene", "is_skeleton")
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_correlation_per_gene_per_gene = get_matrix(daf, "gene", "gene", "correlation_between_markers")

    @barrier daf::DafWriter begin
        indices_of_skeletons = findall(plain_array(stored_is_skeleton_per_gene))
        indices_of_markers = findall(plain_array(stored_is_marker_per_gene))
        n_markers = length(indices_of_markers)

        correlation_per_gene_per_gene = plain_array(stored_correlation_per_gene_per_gene)
        correlation_per_skeleton_per_marker =
            Matrix{Float32}(correlation_per_gene_per_gene[indices_of_skeletons, indices_of_markers])

        is_correlated_with_skeleton_per_gene = zeros(Bool, n_genes)
        max_correlation_per_marker = Vector{Float32}(undef, n_markers)
        scratch_per_marker = Vector{Float32}(undef, n_markers)
        scratch_marker_window = Vector{Float32}(undef, genes_correlation_window)

        mark_is_correlated_with_skeleton_per_gene!(;
            min_gene_correlation,
            min_gene_correlation_quantile,
            genes_correlation_window,
            indices_of_markers,
            correlation_per_skeleton_per_marker,
            is_correlated_with_skeleton_per_gene,
            max_correlation_per_marker,
            scratch_per_marker,
            scratch_marker_window,
        )

        set_vector!(daf, "gene", "is_correlated_with_skeleton", is_correlated_with_skeleton_per_gene; overwrite)
        @debug "Markers correlated with skeleton genes: $(sum(is_correlated_with_skeleton_per_gene))" _group =
            :mcs_results
    end

    return nothing
end

function fill_vector_of_is_correlated_with_skeleton_per_gene!(;
    min_gene_correlation::AbstractFloat,
    min_gene_correlation_quantile::AbstractFloat,
    genes_correlation_window::Integer,
    indices_of_markers::AbstractVector{<:Integer},
    log_fraction_per_metacell_per_skeleton::AbstractMatrix{<:AbstractFloat},
    log_fraction_per_metacell_per_marker::AbstractMatrix{<:AbstractFloat},
    is_correlated_with_skeleton_per_gene::AbstractVector{Bool},
    correlation_per_skeleton_per_marker::AbstractMatrix{<:AbstractFloat},
    max_correlation_per_marker::AbstractVector{<:AbstractFloat},
    zero_correlation_buffers::ZeroCorrelationBuffers,
    scratch_per_marker::AbstractVector{<:AbstractFloat},
    scratch_marker_window::AbstractVector{<:AbstractFloat},
)::Nothing
    zero_cor_between_matrices_columns(  # NOJET
        log_fraction_per_metacell_per_skeleton,
        log_fraction_per_metacell_per_marker;
        result = correlation_per_skeleton_per_marker,
        buffers = zero_correlation_buffers,
    )
    mark_is_correlated_with_skeleton_per_gene!(;
        min_gene_correlation,
        min_gene_correlation_quantile,
        genes_correlation_window,
        indices_of_markers,
        correlation_per_skeleton_per_marker,
        is_correlated_with_skeleton_per_gene,
        max_correlation_per_marker,
        scratch_per_marker,
        scratch_marker_window,
    )
    return nothing
end

# Given the correlation of each marker with each skeleton, mark the markers correlated with the skeleton: those with a
# high enough maximal skeleton correlation, either absolutely (`min_gene_correlation`) or relative to the
# `min_gene_correlation_quantile` of a rolling window of `genes_correlation_window` markers with a similar maximal
# skeleton correlation.
function mark_is_correlated_with_skeleton_per_gene!(;
    min_gene_correlation::AbstractFloat,
    min_gene_correlation_quantile::AbstractFloat,
    genes_correlation_window::Integer,
    indices_of_markers::AbstractVector{<:Integer},
    correlation_per_skeleton_per_marker::AbstractMatrix{<:AbstractFloat},
    is_correlated_with_skeleton_per_gene::AbstractVector{Bool},
    max_correlation_per_marker::AbstractVector{<:AbstractFloat},
    scratch_per_marker::AbstractVector{<:AbstractFloat},
    scratch_marker_window::AbstractVector{<:AbstractFloat},
)::Nothing
    @assert length(scratch_marker_window) >= genes_correlation_window
    n_markers = size(correlation_per_skeleton_per_marker, 2)

    for marker_position in 1:n_markers
        max_correlation_per_marker[marker_position] =
            maximum(@view correlation_per_skeleton_per_marker[:, marker_position])
    end
    @assert_vector(max_correlation_per_marker, n_markers)

    quantile_correlation_per_marker = scratch_per_marker
    rolling_quantile!(
        quantile_correlation_per_marker,
        max_correlation_per_marker,
        min_gene_correlation_quantile;
        window_size = genes_correlation_window,
        scratch = scratch_marker_window,
    )

    for (marker_position, marker_index) in enumerate(indices_of_markers)
        max_correlation = max_correlation_per_marker[marker_position]
        is_correlated_with_skeleton_per_gene[marker_index] =
            ((max_correlation >= quantile_correlation_per_marker[marker_position]) & (max_correlation > 0)) |
            (max_correlation >= min_gene_correlation)
    end
    return nothing
end

"""
    function compute_vector_of_marker_rank_per_gene!(
        daf::DafWriter;
        min_significant_gene_UMIs::Integer = $(DEFAULT.min_significant_gene_UMIs),
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_marker_rank_per_gene`](@ref). To compute this:

 1. Non-marker genes are given a rank of `typemax(UInt32)` regardless of their expression level in the metacells (see
    [`vector_of_is_marker_per_gene`](@ref)).
 2. Compute the median of the (log base 2) of the gene expression level for each marker gene across all the metacells.
 3. Compute the per-marker-per-metacell fold factor (absolute difference of the log expression from the median). As
    usual, we only consider the fold factor if it is based on at least `min_significant_gene_UMIs`, counting the
    metacell UMIs of the gene plus the median expression normalized to the metacell size. Otherwise it is zero.
 4. Invoke [`rank_variables`](@ref) to rank the marker genes from most to least significant.

Non-marker genes are given a rank of `typemax(UInt32)` regardless of their expression level in the metacells.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        vector_of_total_UMIs_per_metacell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_marker_rank_per_gene(CreatedOutput),
    ],
) function compute_vector_of_marker_rank_per_gene!(
    daf::DafWriter;
    min_significant_gene_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_METACELLS,
    overwrite::Bool = false,
)::Nothing
    @assert min_significant_gene_UMIs >= 0
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)

    n_metacells = axis_length(daf, "metacell")
    n_genes = axis_length(daf, "gene")

    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_log_fraction_per_metacell_per_marker = daf["@ metacell @ gene [ is_marker ] :: log_linear_fraction"]
    stored_UMIs_per_metacell_per_marker = daf["@ metacell @ gene [ is_marker ] :: UMIs"]
    stored_total_UMIs_per_metacell = get_vector(daf, "metacell", "total_UMIs")
    stored_median_log_fraction_per_marker = daf["@ metacell @ gene [ is_marker ] :: log_linear_fraction >- Median"]

    @barrier daf::DafWriter begin
        is_marker_per_gene = plain_array(stored_is_marker_per_gene)
        n_markers = sum(is_marker_per_gene)

        log_fraction_per_metacell_per_marker = plain_array(densify(stored_log_fraction_per_metacell_per_marker))
        @assert_matrix(log_fraction_per_metacell_per_marker, n_metacells, n_markers, Columns)

        UMIs_per_metacell_per_marker = plain_array(densify(stored_UMIs_per_metacell_per_marker))
        @assert_matrix(UMIs_per_metacell_per_marker, n_metacells, n_markers, Columns)

        total_UMIs_per_metacell = Vector{Float32}(stored_total_UMIs_per_metacell.array)

        median_log_fraction_per_marker = plain_array(densify(stored_median_log_fraction_per_marker))
        @assert_vector(median_log_fraction_per_marker, n_markers)
        median_fraction_per_marker = 2 .^ median_log_fraction_per_marker .- gene_fraction_regularization

        min_significant_UMIs = Float32(min_significant_gene_UMIs)
        abs_fold_per_metacell_per_marker = Matrix{Float32}(undef, size(log_fraction_per_metacell_per_marker))
        parallel_loop_wo_rng(
            1:n_markers;
            name = "abs_fold_per_metacell_per_marker",
            progress = DebugProgress(n_markers; group = :mcs_loops, desc = "abs_fold_per_metacell_per_marker"),
        ) do marker_index
            @checked_turbo for metacell_index in 1:n_metacells
                abs_fold_per_metacell_per_marker[metacell_index, marker_index] = abs(
                    significant_fold(
                        log_fraction_per_metacell_per_marker[metacell_index, marker_index],
                        median_log_fraction_per_marker[marker_index],
                        Float32(UMIs_per_metacell_per_marker[metacell_index, marker_index]),
                        median_fraction_per_marker[marker_index],
                        total_UMIs_per_metacell[metacell_index],
                        min_significant_UMIs,
                    ),
                )
            end
            return nothing
        end
        abs_fold_per_marker_per_metacell = flipped(abs_fold_per_metacell_per_marker)

        rank_per_marker = rank_variables(abs_fold_per_marker_per_metacell)

        marker_rank_per_gene = fill(typemax(UInt32), n_genes)
        marker_rank_per_gene[is_marker_per_gene] .= rank_per_marker
        set_vector!(daf, "gene", "marker_rank", marker_rank_per_gene; overwrite)
    end
    return nothing
end

"""
    rank_variables(score_per_variable_per_observation::AbstractMatrix{<:AbstractFloat})::AbstractVector{<:Integer}

Given some `score_per_variable_per_observation` matrix, return a vector of the rank of each variable such that the
"most significant" variables are first.

 1. Rank the variables for each observation (1 having the highest score).
 2. For each variable, give it a priority which is a tuple of (1) the minimal rank it has in all observations (2) the
    mean score it has in observations where it has that rank (negated).
 3. Sort the variables according to this priority.

This heuristic is useful for focusing on the "most significant" variables in a data set. It is used by
[`compute_vector_of_marker_rank_per_gene!`](@ref).

# TODO: Move to `TanayLabUtilities`?
"""
function rank_variables(score_per_variable_per_observation::AbstractMatrix{<:AbstractFloat})::AbstractVector{<:Integer}
    @assert_matrix(score_per_variable_per_observation, Columns)
    n_variables, n_observations = size(score_per_variable_per_observation)
    if n_variables <= typemax(UInt16)
        rank_per_variable_per_observation = Matrix{UInt16}(undef, n_variables, n_observations)
    else
        rank_per_variable_per_observation = Matrix{UInt32}(undef, n_variables, n_observations)  # UNTESTED
    end
    return rank_variables_into!(rank_per_variable_per_observation, score_per_variable_per_observation)
end

# The number of variables whose minimal ranks are collected together, by one pass over the observations.
const RANK_VARIABLES_CHUNK_SIZE = 256

# Implement `rank_variables`, using the `rank_per_variable_per_observation` as a buffer.
function rank_variables_into!(
    rank_per_variable_per_observation::AbstractMatrix{<:Unsigned},
    score_per_variable_per_observation::AbstractMatrix{<:AbstractFloat},
)::Vector{Int}
    n_variables, n_observations = size(score_per_variable_per_observation)

    order_per_variable_per_worker = undef_vectors_per_worker(Int, n_variables, max_worker_id(n_observations))
    parallel_loop_wo_rng(
        1:n_observations;
        name = "rank_per_variable_per_observation",
        progress = DebugProgress(n_observations; group = :mcs_loops, desc = "rank_per_variable_per_observation"),
    ) do observation_index
        order_per_variable = order_per_variable_per_worker[current_worker_id(observation_index, n_observations)]
        sortperm!(order_per_variable, view(score_per_variable_per_observation, :, observation_index); rev = true)
        for (rank, variable_index) in enumerate(order_per_variable)
            rank_per_variable_per_observation[variable_index, observation_index] = rank
        end
        return nothing
    end

    # Each chunk of variables reads its part of each observation's column, so the matrices are read in their layout.
    min_rank_per_variable = Vector{Int}(undef, n_variables)
    sum_scores_at_min_rank_per_variable = Vector{Float64}(undef, n_variables)
    n_observations_at_min_rank_per_variable = Vector{Int}(undef, n_variables)
    n_chunks = cld(n_variables, RANK_VARIABLES_CHUNK_SIZE)
    parallel_loop_wo_rng(
        1:n_chunks;
        name = "min_rank_and_mean_score_per_variable",
        progress = DebugProgress(n_chunks; group = :mcs_loops, desc = "min_rank_and_mean_score_per_variable"),
    ) do chunk_index
        first_variable_index = (chunk_index - 1) * RANK_VARIABLES_CHUNK_SIZE + 1
        last_variable_index = min(first_variable_index + RANK_VARIABLES_CHUNK_SIZE - 1, n_variables)
        min_rank_per_variable[first_variable_index:last_variable_index] .= typemax(Int)
        @inbounds for observation_index in 1:n_observations
            for variable_index in first_variable_index:last_variable_index
                rank = rank_per_variable_per_observation[variable_index, observation_index]
                if rank < min_rank_per_variable[variable_index]
                    min_rank_per_variable[variable_index] = rank
                    sum_scores_at_min_rank_per_variable[variable_index] =
                        score_per_variable_per_observation[variable_index, observation_index]
                    n_observations_at_min_rank_per_variable[variable_index] = 1
                elseif rank == min_rank_per_variable[variable_index]
                    sum_scores_at_min_rank_per_variable[variable_index] +=
                        score_per_variable_per_observation[variable_index, observation_index]
                    n_observations_at_min_rank_per_variable[variable_index] += 1
                end
            end
        end
        return nothing
    end

    priority_per_variable = Tuple{Int, Float64}[
        (
            min_rank_per_variable[variable_index],
            -sum_scores_at_min_rank_per_variable[variable_index] /
            n_observations_at_min_rank_per_variable[variable_index],
        ) for variable_index in 1:n_variables
    ]
    return invperm(sortperm(priority_per_variable))
end

"""
    fetch_gmara_vector_of_is_transcription_factor_per_gene!(
        daf::DafWriter;
        species::AbstractString,
        namespace::AbstractString = $(DEFAULT.namespace),
        name_property::Maybe{AbstractString} = $(DEFAULT.name_property),
        version::AbstractString = $(DEFAULT.version),
        cache_dir = $(DEFAULT.cache_dir),
        timeout::Real = $(DEFAULT.timeout),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Fetch and set [`vector_of_is_transcription_factor_per_gene`](@ref) from `Gmara`. The genes are matched by their names
in the `namespace`, which are the per-gene `name_property` (see [`set_gmara_genes_mask!`](@ref)).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput)],
    data = [vector_of_ensembl_per_gene(OptionalInput), vector_of_is_transcription_factor_per_gene(CreatedOutput)],
) function fetch_gmara_vector_of_is_transcription_factor_per_gene!(  # NOT COMPILED
    daf::DafWriter;
    species::AbstractString,
    namespace::AbstractString = "GeneSymbol",
    name_property::Maybe{AbstractString} = nothing,
    version::AbstractString = function_default(set_gmara_genes_mask!, :version),
    cache_dir = function_default(set_gmara_genes_mask!, :cache_dir),
    timeout::Real = function_default(set_gmara_genes_mask!, :timeout),
    overwrite::Bool = false,
)::Nothing
    n_transcription_factors = set_gmara_genes_mask!(
        daf;
        species,
        namespace,
        name_property,
        list = "transcription_factor",
        version,
        cache_dir,
        timeout,
        overwrite,
    )
    @debug "Transcription factors: $(n_transcription_factors)" _group = :mcs_results
    return nothing
end

"""
    fetch_gmara_vector_of_is_regulator_per_gene!(
        daf::DafWriter;
        species::AbstractString,
        namespace::AbstractString = $(DEFAULT.namespace),
        name_property::Maybe{AbstractString} = $(DEFAULT.name_property),
        version::AbstractString = $(DEFAULT.version),
        cache_dir = $(DEFAULT.cache_dir),
        timeout::Real = $(DEFAULT.timeout),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Fetch and set [`vector_of_is_regulator_per_gene`](@ref) from `Gmara`. The genes are matched by their names in the
`namespace`, which are the per-gene `name_property` (see [`set_gmara_genes_mask!`](@ref)).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput)],
    data = [vector_of_ensembl_per_gene(OptionalInput), vector_of_is_regulator_per_gene(CreatedOutput)],
) function fetch_gmara_vector_of_is_regulator_per_gene!(  # NOT COMPILED
    daf::DafWriter;
    species::AbstractString,
    namespace::AbstractString = "GeneSymbol",
    name_property::Maybe{AbstractString} = nothing,
    version::AbstractString = function_default(set_gmara_genes_mask!, :version),
    cache_dir = function_default(set_gmara_genes_mask!, :cache_dir),
    timeout::Real = function_default(set_gmara_genes_mask!, :timeout),
    overwrite::Bool = false,
)::Nothing
    n_regulators = set_gmara_genes_mask!(
        daf;
        species,
        namespace,
        name_property,
        list = "regulator",
        version,
        cache_dir,
        timeout,
        overwrite,
    )
    @debug "Regulators: $(n_regulators)" _group = :mcs_results
    return nothing
end

"""
    function compute_vector_of_is_skeleton_per_gene!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_is_skeleton_per_gene`](@ref). We just pick the genes that are regulators and markers, and
are not excluded, lateral or forbidden.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [gene_axis(RequiredInput)],
    data = [
        vector_of_is_regulator_per_gene(RequiredInput),
        vector_of_is_excluded_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        vector_of_is_forbidden_per_gene(RequiredInput),
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_skeleton_per_gene(CreatedOutput),
    ],
) function compute_vector_of_is_skeleton_per_gene!(daf::DafWriter; overwrite::Bool = false)::Nothing
    stored_is_regulator_per_gene = get_vector(daf, "gene", "is_regulator")
    stored_is_excluded_per_gene = get_vector(daf, "gene", "is_excluded")
    stored_is_lateral_per_gene = get_vector(daf, "gene", "is_lateral")
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_is_forbidden_per_gene = get_vector(daf, "gene", "is_forbidden")
    name_per_gene = axis_vector(daf, "gene")

    @barrier daf::DafWriter begin
        is_skeleton_per_gene = plain_array(stored_is_regulator_per_gene) .& plain_array(stored_is_marker_per_gene)
        is_skeleton_per_gene .&= .!plain_array(stored_is_excluded_per_gene)
        is_skeleton_per_gene .&= .!plain_array(stored_is_lateral_per_gene)
        is_skeleton_per_gene .&= .!plain_array(stored_is_forbidden_per_gene)
        @assert any(is_skeleton_per_gene)
        set_vector!(daf, "gene", "is_skeleton", is_skeleton_per_gene; overwrite)
        name_per_skeleton = sort(name_per_gene[is_skeleton_per_gene])
        @debug "Skeletons: $(length(name_per_skeleton)) [ $(join(name_per_skeleton, ", ")) ]" _group = :mcs_results
    end
    return nothing
end

"""
    compute_gene_report(;
        daf::DafReader,
        base_daf::Maybe{DafReader} = nothing,
        regulators_count::Integer = $(DEFAULT.regulators_count),
    )::DataFrame

Return a per-marker-gene report as a `DataFrame`, one row per marker gene, sorted by `rank`. Its columns are:

  - `gene` - the gene name.
  - `rank` - the gene's rank as a marker (`1` being the most significant; see
    [`vector_of_marker_rank_per_gene`](@ref)).
  - `lat?`, `tf?`, `reg?`, `skl?` - whether the gene is lateral, a transcription factor, a regulator, or a skeleton
    gene.
  - `mrk` and `mrk_c`, `lat` and `lat_c`, `reg` and `reg_c`, `skl` and `skl_c` - the most correlated marker / lateral /
    regulator / skeleton gene (other than the gene itself) and that correlation, from
    [`matrix_of_correlation_between_markers_per_gene_per_gene`](@ref). Since only markers are correlated, e.g. `lat` is
    the most correlated lateral *marker*. An empty set (e.g. no regulators) yields an empty name and a zero correlation.

When `base_daf` (the round-0 model) is given, three more columns compare each gene's punctuated
base-neighborhood correlation in `daf` against `base_daf`, over the base blocks where the gene is scored (has a non-zero
correlation) at round 0:

  - `delta` - the mean change in the correlation from `base_daf`.
  - `imp_f` - the fraction of the base blocks where the correlation significantly improved (increased by at least
    `0.05`).
  - `deg_f` - the fraction of the base blocks where the correlation significantly degraded (decreased by at least
    `0.05`).

These three columns are omitted when `base_daf` is `nothing` (that is, when `daf` is itself the round-0 model).

When the repository also holds the module sharing (see
[`Metacells.AnalyzeBlocks.compute_module_sharing_at_changed_base_blocks!`](@ref)),
`2 + 2 * 2 * regulators_count` more columns say what the gene moved *with*, where `imp_f` and `deg_f` say only how often
it moved:

  - `imp_no_mod_f` - the mean fraction of the cells in which the gene is in no module at all, over the base blocks
    where it improved.
  - `imp_reg1` ... and `imp_reg1_f` ... - the `regulators_count` regulators it most often shares a module with there,
    most often first, and those fractions. A gene sharing a module with fewer regulators than that is padded with an
    empty name and a zero fraction.
  - `deg_no_mod_f`, `deg_reg1` ... and `deg_reg1_f` ... - the same, over the base blocks where it degraded.

These columns are omitted when the repository does not hold the module sharing.

# Daf

$(CONTRACT1)

# Base

Only if `base_daf` is given.

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "daf",
    axes = [gene_axis(RequiredInput), base_block_axis(OptionalInput)],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_marker_rank_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        vector_of_is_transcription_factor_per_gene(RequiredInput),
        vector_of_is_regulator_per_gene(RequiredInput),
        vector_of_is_skeleton_per_gene(RequiredInput),
        matrix_of_correlation_between_markers_per_gene_per_gene(RequiredInput),
        matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block(
            OptionalInput,
        ),
        vector_of_mean_no_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_gene(OptionalInput),
        vector_of_mean_no_module_fraction_in_base_neighborhood_cells_at_degraded_base_blocks_per_gene(OptionalInput),
        matrix_of_mean_shared_module_fraction_in_base_neighborhood_cells_at_improved_base_blocks_per_regulator_per_gene(
            OptionalInput,
        ),
        matrix_of_mean_shared_module_fraction_in_base_neighborhood_cells_at_degraded_base_blocks_per_regulator_per_gene(
            OptionalInput,
        ),
    ],
) Contract(;
    name = "base_daf",
    axes = [gene_axis(RequiredInput), base_block_axis(RequiredInput)],
    data = [
        matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block(
            RequiredInput,
        ),
    ],
) function compute_gene_report(;  # NOT COMPILED
    daf::DafReader,
    base_daf::Maybe{DafReader} = nothing,
    regulators_count::Integer = 5,
)::DataFrame
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    gene_name_per_gene = axis_vector(daf, "gene")
    stored_is_lateral_per_gene = get_vector(daf, "gene", "is_lateral")
    stored_is_transcription_factor_per_gene = get_vector(daf, "gene", "is_transcription_factor")
    stored_is_regulator_per_gene = get_vector(daf, "gene", "is_regulator")
    stored_is_skeleton_per_gene = get_vector(daf, "gene", "is_skeleton")
    stored_marker_rank_per_gene = get_vector(daf, "gene", "marker_rank")
    stored_correlation_per_gene_per_gene = get_matrix(daf, "gene", "gene", "correlation_between_markers")

    return @barrier (base_daf::Maybe{DafReader}, daf::DafReader) begin
        is_marker_per_gene = plain_array(stored_is_marker_per_gene)
        indices_of_markers = findall(is_marker_per_gene)

        gene_name_per_marker = gene_name_per_gene[indices_of_markers]
        is_lateral_per_gene = plain_array(stored_is_lateral_per_gene)
        is_transcription_factor_per_gene = plain_array(stored_is_transcription_factor_per_gene)
        is_regulator_per_gene = plain_array(stored_is_regulator_per_gene)
        is_skeleton_per_gene = plain_array(stored_is_skeleton_per_gene)

        correlation_per_gene_per_gene = plain_array(stored_correlation_per_gene_per_gene)
        correlation_per_marker_per_marker =
            Matrix{Float32}(correlation_per_gene_per_gene[indices_of_markers, indices_of_markers])

        top_marker, top_marker_correlation = most_correlated_gene_in_set_per_marker(
            correlation_per_marker_per_marker,
            gene_name_per_marker,
            indices_of_markers,
            is_marker_per_gene,
        )
        top_lateral, top_lateral_correlation = most_correlated_gene_in_set_per_marker(
            correlation_per_marker_per_marker,
            gene_name_per_marker,
            indices_of_markers,
            is_lateral_per_gene,
        )
        top_regulator, top_regulator_correlation = most_correlated_gene_in_set_per_marker(
            correlation_per_marker_per_marker,
            gene_name_per_marker,
            indices_of_markers,
            is_regulator_per_gene,
        )
        top_skeleton, top_skeleton_correlation = most_correlated_gene_in_set_per_marker(
            correlation_per_marker_per_marker,
            gene_name_per_marker,
            indices_of_markers,
            is_skeleton_per_gene,
        )

        data_frame = DataFrame(
            "gene" => gene_name_per_marker,
            "rank" => plain_array(stored_marker_rank_per_gene)[indices_of_markers],
            "lat?" => is_lateral_per_gene[indices_of_markers],
            "tf?" => is_transcription_factor_per_gene[indices_of_markers],
            "reg?" => is_regulator_per_gene[indices_of_markers],
            "skl?" => is_skeleton_per_gene[indices_of_markers],
            "mrk" => top_marker,
            "mrk_c" => top_marker_correlation,
            "lat" => top_lateral,
            "lat_c" => top_lateral_correlation,
            "reg" => top_regulator,
            "reg_c" => top_regulator_correlation,
            "skl" => top_skeleton,
            "skl_c" => top_skeleton_correlation,
        )

        if base_daf !== nothing
            delta_per_marker, improved_per_marker, degraded_per_marker = correlation_change_per_marker(;
                daf,
                base_daf,
                property_name = "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
                indices_of_markers,
            )
            data_frame[!, "delta"] = delta_per_marker
            data_frame[!, "imp_f"] = improved_per_marker
            data_frame[!, "deg_f"] = degraded_per_marker
        end

        for (prefix, side) in (("imp", "improved"), ("deg", "degraded"))
            collect_module_sharing_columns!(
                data_frame,
                daf,
                gene_name_per_gene,
                indices_of_markers,
                regulators_count,
                prefix,
                side,
            )
        end

        sort!(data_frame, "rank")
    end
end

# Add to the report, for one of the two sides, how often each marker gene is in no module there and which regulators it
# most often shares one with. A repository which was never asked for the module sharing has no such columns.
Base.@nospecializeinfer function collect_module_sharing_columns!(  # NOT COMPILED
    data_frame::DataFrame,
    @nospecialize(daf::DafReader),
    gene_name_per_gene::AbstractVector{<:AbstractString},
    indices_of_markers::AbstractVector{<:Integer},
    regulators_count::Integer,
    prefix::AbstractString,
    side::AbstractString,
)::Nothing
    no_module_fraction_per_gene = get_vector(
        daf,
        "gene",
        "mean_no_module_fraction_in_base_neighborhood_cells_at_$(side)_base_blocks";
        default = nothing,
    )
    shared_fraction_per_regulator_per_gene = get_matrix(
        daf,
        "gene",
        "gene",
        "mean_shared_module_fraction_in_base_neighborhood_cells_at_$(side)_base_blocks";
        default = nothing,
    )
    if no_module_fraction_per_gene === nothing || shared_fraction_per_regulator_per_gene === nothing
        return nothing
    end

    @barrier begin
        data_frame[!, "$(prefix)_no_mod_f"] = plain_array(no_module_fraction_per_gene)[indices_of_markers]

        name_per_marker_per_rank, fraction_per_marker_per_rank = top_shared_regulators_per_marker(
            plain_array(shared_fraction_per_regulator_per_gene),
            gene_name_per_gene,
            indices_of_markers,
            regulators_count,
        )
        for rank in 1:regulators_count
            data_frame[!, "$(prefix)_reg$(rank)"] = name_per_marker_per_rank[rank]
            data_frame[!, "$(prefix)_reg$(rank)_f"] = fraction_per_marker_per_rank[rank]
        end
    end

    return nothing
end

# For each marker gene, the `regulators_count` regulators it most often shares a module with and those fractions, most
# often first, returned per rank rather than per marker so each is a report column. The matrix holds the regulators in
# its rows and the genes in its columns. A gene sharing a module with fewer regulators than that is padded with an empty
# name and a zero fraction, as an empty set of correlations is.
function top_shared_regulators_per_marker(  # NOT COMPILED
    shared_fraction_per_regulator_per_gene::AbstractMatrix{<:Real},
    gene_name_per_gene::AbstractVector{<:AbstractString},
    indices_of_markers::AbstractVector{<:Integer},
    regulators_count::Integer,
)::Tuple{Vector{Vector{AbstractString}}, Vector{Vector{Float32}}}
    n_markers = length(indices_of_markers)
    name_per_marker_per_rank =
        Vector{AbstractString}[Vector{AbstractString}(undef, n_markers) for _ in 1:regulators_count]
    fraction_per_marker_per_rank = Vector{Float32}[zeros(Float32, n_markers) for _ in 1:regulators_count]

    parallel_loop_wo_rng(1:n_markers; name = "top_shared_regulators_per_marker") do marker_position
        gene_index = indices_of_markers[marker_position]
        @views shared_fraction_per_regulator = shared_fraction_per_regulator_per_gene[:, gene_index]
        regulator_indices = findall(!iszero, shared_fraction_per_regulator)
        order = sortperm(shared_fraction_per_regulator[regulator_indices]; rev = true)
        for rank in 1:regulators_count
            if rank <= length(order)
                regulator_index = regulator_indices[order[rank]]
                name_per_marker_per_rank[rank][marker_position] = gene_name_per_gene[regulator_index]
                fraction_per_marker_per_rank[rank][marker_position] = shared_fraction_per_regulator[regulator_index]
            else
                name_per_marker_per_rank[rank][marker_position] = ""
            end
        end
        return nothing
    end

    return (name_per_marker_per_rank, fraction_per_marker_per_rank)
end

# For each marker gene, the gene in the set (restricted to markers, since only markers are correlated) most correlated
# with it and that correlation, excluding the gene itself. An empty set yields an empty name and a zero correlation.
function most_correlated_gene_in_set_per_marker(  # NOT COMPILED
    correlation_per_marker_per_marker::AbstractMatrix{<:Real},
    gene_name_per_marker::AbstractVector{<:AbstractString},
    indices_of_markers::AbstractVector{<:Integer},
    is_in_set_per_gene::AbstractVector{Bool},
)::Tuple{Vector{AbstractString}, Vector{Float32}}
    n_markers = length(indices_of_markers)
    set_marker_positions =
        Int[position for (position, gene_index) in enumerate(indices_of_markers) if is_in_set_per_gene[gene_index]]
    top_gene_per_marker = Vector{AbstractString}(undef, n_markers)
    top_correlation_per_marker = Vector{Float32}(undef, n_markers)
    parallel_loop_wo_rng(1:n_markers; name = "most_correlated_gene_in_set_per_marker") do marker_position
        best_position = 0
        best_correlation = -Inf32  # Only seeds the maximum (approved); "none" is `best_position == 0`.
        for set_position in set_marker_positions
            if set_position != marker_position
                correlation = correlation_per_marker_per_marker[marker_position, set_position]
                if correlation > best_correlation
                    best_correlation = correlation
                    best_position = set_position
                end
            end
        end
        if best_position == 0
            top_gene_per_marker[marker_position] = ""
            top_correlation_per_marker[marker_position] = 0.0
        else
            top_gene_per_marker[marker_position] = gene_name_per_marker[best_position]
            top_correlation_per_marker[marker_position] = best_correlation
        end
        return nothing
    end
    return (top_gene_per_marker, top_correlation_per_marker)
end

# For a base-neighborhood correlation matrix (gene X base_block), the per-marker mean change from the round-0 `base_daf`
# and the fraction of the base blocks in which the gene significantly improved (by at least `0.05`) or degraded, over
# the base blocks where the gene is scored (has a non-zero correlation) at round 0.
Base.@nospecializeinfer function correlation_change_per_marker(;
    @nospecialize(daf::DafReader),
    @nospecialize(base_daf::DafReader),
    property_name::AbstractString,
    indices_of_markers::AbstractVector{<:Integer},
)::Tuple{Vector{Float32}, Vector{Float32}, Vector{Float32}}
    stored_correlation_per_gene_per_base_block = get_matrix(daf, "gene", "base_block", property_name)
    stored_base_correlation_per_gene_per_base_block = get_matrix(base_daf, "gene", "base_block", property_name)
    name_per_base_block = axis_vector(daf, "base_block")
    base_name_per_base_block = axis_vector(base_daf, "base_block")
    n_markers = length(indices_of_markers)
    delta_per_marker = zeros(Float32, n_markers)
    improved_per_marker = zeros(Float32, n_markers)
    degraded_per_marker = zeros(Float32, n_markers)
    @barrier begin
        @assert is_equal_array(name_per_base_block, base_name_per_base_block)
        correlation_per_gene_per_base_block = plain_array(stored_correlation_per_gene_per_base_block)
        base_correlation_per_gene_per_base_block = plain_array(stored_base_correlation_per_gene_per_base_block)
        n_base_blocks = size(base_correlation_per_gene_per_base_block, 2)
        for (marker_position, gene_index) in enumerate(indices_of_markers)
            @views correlation_per_base_block = correlation_per_gene_per_base_block[gene_index, :]
            @views base_correlation_per_base_block = base_correlation_per_gene_per_base_block[gene_index, :]
            n_relevant = 0
            sum_delta = 0.0
            n_improved = 0
            n_degraded = 0
            for base_block in 1:n_base_blocks
                base_correlation = base_correlation_per_base_block[base_block]
                if base_correlation != 0
                    n_relevant += 1
                    delta = correlation_per_base_block[base_block] - base_correlation
                    sum_delta += delta
                    if delta >= 0.05
                        n_improved += 1
                    elseif delta <= -0.05
                        n_degraded += 1
                    end
                end
            end
            if n_relevant > 0
                delta_per_marker[marker_position] = sum_delta / n_relevant
                improved_per_marker[marker_position] = n_improved / n_relevant
                degraded_per_marker[marker_position] = n_degraded / n_relevant
            end
        end
    end
    return (delta_per_marker, improved_per_marker, degraded_per_marker)
end

"""
    compute_skeleton_report(;
        daf::DafReader,
        base_daf::Maybe{DafReader} = nothing,
    )::DataFrame

Return a per-skeleton-gene report as a `DataFrame`, one row per skeleton gene, sorted by the total number of markers
most correlated with it (descending). Each marker gene is assigned to the single skeleton gene it is most correlated
with (from [`matrix_of_correlation_between_markers_per_gene_per_gene`](@ref), excluding itself), and split into lateral
(`lat`) markers and pertinent (`pert`, non-lateral) markers. Apart from the `gene` (skeleton name) column, every
statistic is emitted as a `lat_<name>`, `lat_<name>_r`, `pert_<name>` trio - the lateral value, its ratio out of the
lateral-plus-pertinent total, and the pertinent value. The statistics are:

  - `#` - the number of markers most correlated with this skeleton.

When `base_daf` (the round-0 model) is given, three more statistics aggregate the [`compute_gene_report`](@ref)
punctuated values of those markers - where each marker's `delta` correlation is the mean over its base blocks
(with a non-zero round-0 correlation) of `round_N - round_0`, and `imp_f` / `deg_f` are the fractions of its base blocks
that significantly improved / degraded (by at least `0.05`):

  - `imp_f` - the mean of the markers' improved fractions.
  - `deg_f` - the mean of the markers' degraded fractions.
  - `delta` - the mean of the markers' delta correlations.

These comparison statistics are omitted when `base_daf` is `nothing`.

# Daf

$(CONTRACT1)

# Base

Only if `base_daf` is given.

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "daf",
    axes = [gene_axis(RequiredInput), base_block_axis(OptionalInput)],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_skeleton_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        matrix_of_correlation_between_markers_per_gene_per_gene(RequiredInput),
        matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block(
            OptionalInput,
        ),
    ],
) Contract(;
    name = "base_daf",
    axes = [gene_axis(RequiredInput), base_block_axis(RequiredInput)],
    data = [
        matrix_of_correlation_between_base_neighborhood_cells_and_punctuated_metacells_per_gene_per_base_block(
            RequiredInput,
        ),
    ],
) function compute_skeleton_report(; daf::DafReader, base_daf::Maybe{DafReader} = nothing)::DataFrame
    stored_is_marker_per_gene = get_vector(daf, "gene", "is_marker")
    stored_is_skeleton_per_gene = get_vector(daf, "gene", "is_skeleton")
    stored_is_lateral_per_gene = get_vector(daf, "gene", "is_lateral")
    gene_name_per_gene = axis_vector(daf, "gene")
    stored_correlation_per_gene_per_gene = get_matrix(daf, "gene", "gene", "correlation_between_markers")

    return @barrier (base_daf::Maybe{DafReader}, daf::DafReader) begin
        indices_of_markers = findall(plain_array(stored_is_marker_per_gene))
        n_markers = length(indices_of_markers)

        indices_of_skeletons = findall(plain_array(stored_is_skeleton_per_gene))
        n_skeletons = length(indices_of_skeletons)

        is_lateral_per_gene = plain_array(stored_is_lateral_per_gene)

        correlation_per_gene_per_gene = plain_array(stored_correlation_per_gene_per_gene)
        correlation_per_marker_per_skeleton =
            Matrix{Float32}(correlation_per_gene_per_gene[indices_of_markers, indices_of_skeletons])

        # Assign each marker to the skeleton it is most correlated with (excluding itself when it is a skeleton), and
        # note whether it is lateral. A marker with no other skeleton is assigned to none (position 0), and isn't
        # counted.
        top_skeleton_per_marker = Vector{Int}(undef, n_markers)
        is_lateral_per_marker = Vector{Bool}(undef, n_markers)
        for marker_position in 1:n_markers
            marker_gene_index = indices_of_markers[marker_position]
            is_lateral_per_marker[marker_position] = is_lateral_per_gene[marker_gene_index]
            best_skeleton_position = 0
            best_correlation = -Inf32  # Only seeds the maximum (approved); "none" is `best_skeleton_position == 0`.
            for skeleton_position in 1:n_skeletons
                if indices_of_skeletons[skeleton_position] == marker_gene_index
                    continue
                end
                correlation = correlation_per_marker_per_skeleton[marker_position, skeleton_position]
                if correlation > best_correlation
                    best_correlation = correlation
                    best_skeleton_position = skeleton_position
                end
            end
            top_skeleton_per_marker[marker_position] = best_skeleton_position
        end

        change_per_marker = nothing
        if base_daf !== nothing
            change_per_marker = correlation_change_per_marker(;
                daf,
                base_daf,
                property_name = "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
                indices_of_markers,
            )
        end

        lateral_count_per_skeleton = zeros(Int, n_skeletons)
        pertinent_count_per_skeleton = zeros(Int, n_skeletons)
        for marker_position in 1:n_markers
            skeleton = top_skeleton_per_marker[marker_position]
            if skeleton == 0
                continue
            end
            if is_lateral_per_marker[marker_position]
                lateral_count_per_skeleton[skeleton] += 1
            else
                pertinent_count_per_skeleton[skeleton] += 1
            end
        end
        total_count_per_skeleton = lateral_count_per_skeleton .+ pertinent_count_per_skeleton

        data_frame = DataFrame(; gene = gene_name_per_gene[indices_of_skeletons])
        add_skeleton_trio!(data_frame, "#", lateral_count_per_skeleton, pertinent_count_per_skeleton)

        # Each statistic is a `lat_<name>`, `lat_<name>_r`, `pert_<name>` trio (the lateral value, its ratio out of the
        # total, and the pertinent value). Over the grouped markers it aggregates the gene report's per-marker values:
        # the mean of the improved (`imp_f`) and degraded (`deg_f`) base-block fractions and of the `delta` correlation.
        if change_per_marker !== nothing
            delta_per_marker, improved_per_marker, degraded_per_marker = change_per_marker
            for (statistic_name, value_per_marker) in
                (("imp_f", improved_per_marker), ("deg_f", degraded_per_marker), ("delta", delta_per_marker))
                lateral_sum_per_skeleton =
                    sum_per_skeleton(top_skeleton_per_marker, is_lateral_per_marker, value_per_marker, n_skeletons)
                pertinent_sum_per_skeleton =
                    sum_per_skeleton(top_skeleton_per_marker, .!is_lateral_per_marker, value_per_marker, n_skeletons)
                add_skeleton_trio!(
                    data_frame,
                    statistic_name,
                    mean_per_skeleton(lateral_sum_per_skeleton, lateral_count_per_skeleton),
                    mean_per_skeleton(pertinent_sum_per_skeleton, pertinent_count_per_skeleton),
                )
            end
        end

        data_frame[sortperm(total_count_per_skeleton; rev = true), :]
    end
end

# The per-skeleton sum of a per-marker value over the markers of a category (grouped by their most-correlated skeleton).
function sum_per_skeleton(
    top_skeleton_per_marker::AbstractVector{<:Integer},
    is_in_category_per_marker::AbstractVector{Bool},
    value_per_marker::AbstractVector{<:Real},
    n_skeletons::Integer,
)::Vector{Float32}
    n_markers = length(top_skeleton_per_marker)
    sums_per_skeleton = zeros(Float32, n_skeletons)
    for marker_position in 1:n_markers
        skeleton = top_skeleton_per_marker[marker_position]
        if skeleton > 0 && is_in_category_per_marker[marker_position]
            sums_per_skeleton[skeleton] += value_per_marker[marker_position]
        end
    end
    return sums_per_skeleton
end

# The mean per skeleton (the sum divided by the count, or zero where the count is zero).
function mean_per_skeleton(
    sum_per_skeleton::AbstractVector{<:Real},
    count_per_skeleton::AbstractVector{<:Integer},
)::Vector{Float32}
    n_skeletons = length(count_per_skeleton)
    return Float32[
        count_per_skeleton[skeleton] > 0 ? sum_per_skeleton[skeleton] / count_per_skeleton[skeleton] : 0.0f0 for
        skeleton in 1:n_skeletons
    ]
end

# Add a `lat_<name>`, `lat_<name>_r` (the lateral value's ratio out of the lateral-plus-pertinent total), `pert_<name>`
# trio of columns to the report.
function add_skeleton_trio!(
    data_frame::DataFrame,
    name::AbstractString,
    lateral_per_skeleton::AbstractVector{<:Real},
    pertinent_per_skeleton::AbstractVector{<:Real},
)::Nothing
    n_skeletons = length(lateral_per_skeleton)
    data_frame[!, "lat_$(name)"] = lateral_per_skeleton
    data_frame[!, "lat_$(name)_r"] = Float32[
        if lateral_per_skeleton[skeleton] + pertinent_per_skeleton[skeleton] != 0
            lateral_per_skeleton[skeleton] / (lateral_per_skeleton[skeleton] + pertinent_per_skeleton[skeleton])
        else
            0.0f0
        end for skeleton in 1:n_skeletons
    ]
    data_frame[!, "pert_$(name)"] = pertinent_per_skeleton
    return nothing
end

end  # module
