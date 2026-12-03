"""
Do simple per-cell analysis.
"""
module AnalyzeCells

export cell_group_membership_from_block_neighborhoods
export compute_vector_of_is_base_outlier_per_cell!
export compute_vector_of_metacell_per_cell_by_absorption!
export compute_vector_of_total_UMIs_per_cell!
export own_block_punctuated_correlation_per_gene_per_block!
export sparse_cell_reference_correlation_per_gene_per_group!

using Base.Threads
using DataAxesFormats
using SparseArrays
using StatsBase
using TanayLabUtilities

using ..Contracts

# Needed because of JET:
import Metacells.Contracts.cell_axis
import Metacells.Contracts.gene_axis
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_cell
import Metacells.Contracts.metacell_axis
import Metacells.Contracts.vector_of_is_base_outlier_per_cell
import Metacells.Contracts.vector_of_is_deviant_per_cell
import Metacells.Contracts.vector_of_is_excluded_per_cell
import Metacells.Contracts.vector_of_is_excluded_per_gene
import Metacells.Contracts.vector_of_metacell_per_cell
import Metacells.Contracts.vector_of_projected_metacell_per_cell
import Metacells.Contracts.vector_of_total_UMIs_per_cell

"""
    function compute_vector_of_total_UMIs_per_cell!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_total_UMIs_per_cell`](@ref).

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(;
    axes = [cell_axis(RequiredInput), gene_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_gene(RequiredInput),
        vector_of_is_excluded_per_cell(OptionalInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(CreatedOutput),
    ],
) function compute_vector_of_total_UMIs_per_cell!(  # UNTESTED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    total_UMIs_per_cell = daf["@ gene [ ! is_excluded ] @ cell :: UMIs >- Sum type UInt32"].array
    is_excluded_per_cell = get_vector(daf, "cell", "is_excluded"; default = false).array
    @assert all(
        cell_index -> is_excluded_per_cell[cell_index] || total_UMIs_per_cell[cell_index] > 0,
        eachindex(total_UMIs_per_cell),
    ) "a non-excluded cell has no UMIs"
    set_vector!(daf, "cell", "total_UMIs", total_UMIs_per_cell; overwrite)
    @debug "Mean (included) UMIs per cell: $(mean(total_UMIs_per_cell))" _group = :mcs_results
    return nothing
end

"""
    function compute_vector_of_is_base_outlier_per_cell!(;
        cells_daf::DafWriter,
        metacells_daf::DafReader,
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_is_base_outlier_per_cell`](@ref), which is the cells the `metacells_daf` assignment has no
metacell for.

The mask is set in the `cells_daf` rather than beside the assignment it is read from, because it has to outlive it. Each
sharpening round writes an assignment of its own, and in each of them a cell may have no metacell for either of two
reasons: the round ejected it, in which case the round after it may place the cell, or the metacells we started from
never placed it, in which case it stays out for good. Only the cells can still tell the two apart.

# Cells

$(CONTRACT1)

# Metacells

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "cells_daf",
    axes = [cell_axis(RequiredInput)],
    data = [vector_of_is_base_outlier_per_cell(GuaranteedOutput)],
) Contract(;
    name = "metacells_daf",
    axes = [cell_axis(RequiredInput)],
    data = [vector_of_metacell_per_cell(RequiredInput)],
) function compute_vector_of_is_base_outlier_per_cell!(;
    cells_daf::DafWriter,
    metacells_daf::DafReader,
    overwrite::Bool = false,
)::Nothing
    is_base_outlier_per_cell = bestify(isempty.(plain_array(get_vector(metacells_daf, "cell", "metacell"))))
    set_vector!(cells_daf, "cell", "is_base_outlier", is_base_outlier_per_cell; overwrite)
    @debug "Base outlier cells: $(sum(is_base_outlier_per_cell)) out of $(length(is_base_outlier_per_cell))" _group =
        :mcs_results
    return nothing
end

const ABSORPTION_FOCUS_CONTRACT = Contract(;
    name = "focus_daf",
    axes = [cell_axis(RequiredInput)],
    data = [vector_of_metacell_per_cell(RequiredInput)],
)

"""
    function compute_vector_of_metacell_per_cell_by_absorption!(;
        full_daf::DafWriter,
        focus_daf::DafReader,
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_metacell_per_cell`](@ref) of the cells of the `full_daf`, by absorbing them into the
metacells of the `focus_daf`. The `focus_daf` is typically the last sharpening round of a focus set. The `full_daf`
holds all the cells, with their projection on that round.

A cell that has a metacell in the `focus_daf` keeps it. The cells of the `focus_daf` are found in the `full_daf` by
name. Any other cell takes its [`vector_of_projected_metacell_per_cell`](@ref), unless it is excluded, a base outlier,
or deviant. Such cells have no metacell. A cell of the `focus_daf` that has no metacell there (an outlier of the round)
is absorbed like any other cell.

# Full

$(CONTRACT1)

# Focus

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "full_daf",
    axes = [cell_axis(RequiredInput), metacell_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_cell(RequiredInput),
        vector_of_is_base_outlier_per_cell(RequiredInput),
        vector_of_projected_metacell_per_cell(RequiredInput),
        vector_of_is_deviant_per_cell(RequiredInput),
        vector_of_metacell_per_cell(GuaranteedOutput),
    ],
) ABSORPTION_FOCUS_CONTRACT function compute_vector_of_metacell_per_cell_by_absorption!(;
    full_daf::DafWriter,
    focus_daf::DafReader,
    overwrite::Bool = false,
)::Nothing
    is_excluded_per_full_cell = densify(get_vector(full_daf, "cell", "is_excluded").array)
    is_base_outlier_per_full_cell = densify(get_vector(full_daf, "cell", "is_base_outlier").array)
    is_deviant_per_full_cell = densify(get_vector(full_daf, "cell", "is_deviant").array)
    projected_metacell_index_per_full_cell =
        axis_indices(full_daf, "metacell", get_vector(full_daf, "cell", "projected_metacell").array; allow_empty = true)
    is_projected_per_full_cell = projected_metacell_index_per_full_cell .> 0
    @assert !any(is_projected_per_full_cell .& is_excluded_per_full_cell) "an excluded cell has a projected metacell"

    full_cell_index_per_focus_cell = axis_indices(full_daf, "cell", axis_vector(focus_daf, "cell"))
    metacell_index_per_focus_cell =
        axis_indices(full_daf, "metacell", get_vector(focus_daf, "cell", "metacell").array; allow_empty = true)
    is_kept_per_focus_cell = metacell_index_per_focus_cell .> 0
    full_cell_index_per_kept_cell = full_cell_index_per_focus_cell[is_kept_per_focus_cell]

    n_full_cells = length(is_excluded_per_full_cell)
    is_kept_per_full_cell = zeros(Bool, n_full_cells)
    is_kept_per_full_cell[full_cell_index_per_kept_cell] .= true
    @assert !any(is_kept_per_full_cell .& is_excluded_per_full_cell) "an excluded cell has a focus metacell"

    is_refused_per_full_cell = is_excluded_per_full_cell .| is_base_outlier_per_full_cell .| is_deviant_per_full_cell
    is_absorbed_per_full_cell = .!is_kept_per_full_cell .& .!is_refused_per_full_cell
    @assert all(is_projected_per_full_cell[is_absorbed_per_full_cell]) "a cell to absorb has no projected metacell"

    metacell_index_per_full_cell = ifelse.(
        is_absorbed_per_full_cell,
        projected_metacell_index_per_full_cell,
        zero(eltype(projected_metacell_index_per_full_cell)),
    )
    metacell_index_per_full_cell[full_cell_index_per_kept_cell] .= metacell_index_per_focus_cell[is_kept_per_focus_cell]

    name_per_metacell = axis_vector(full_daf, "metacell")
    metacell_per_full_cell = AbstractString[
        metacell_index == 0 ? "" : name_per_metacell[metacell_index] for metacell_index in metacell_index_per_full_cell
    ]
    set_vector!(full_daf, "cell", "metacell", metacell_per_full_cell; overwrite)

    is_left_per_full_cell = .!is_kept_per_full_cell .& .!is_absorbed_per_full_cell
    n_excluded_cells = sum(is_left_per_full_cell .& is_excluded_per_full_cell)
    n_base_outlier_cells = sum(is_left_per_full_cell .& .!is_excluded_per_full_cell .& is_base_outlier_per_full_cell)
    n_deviant_cells = sum(is_left_per_full_cell) - n_excluded_cells - n_base_outlier_cells
    @debug (
        "Kept cells: $(length(full_cell_index_per_kept_cell)) absorbed: $(sum(is_absorbed_per_full_cell))" *
        " deviant: $(n_deviant_cells) base outliers: $(n_base_outlier_cells) excluded: $(n_excluded_cells)" *
        " out of $(n_full_cells)"
    ) _group = :mcs_results
    return nothing
end

# Build the (group X cell) boolean membership matrix for a block-neighborhood grouping: cell `cell` in block
# `block_index_per_cell[cell]` is a member of group `group` iff `is_in_neighborhood_per_block_per_group[block, group]`,
# for cells with `is_participating_per_cell`. Columns are cells, so a cell's groups are a single CSC column walk in
# `sparse_cell_reference_correlation_per_gene_per_group!`. Non-participating cells (no metacell / outside all
# neighborhoods) are members of no group.
function cell_group_membership_from_block_neighborhoods(  # UNTESTED
    block_index_per_cell::AbstractVector{<:Integer},
    is_in_neighborhood_per_block_per_group::AbstractMatrix{Bool},
    is_participating_per_cell::Union{AbstractVector{Bool}, BitVector},
)::SparseMatrixCSC{Bool, Int32}
    n_cells = length(block_index_per_cell)
    n_blocks, n_groups = size(is_in_neighborhood_per_block_per_group)
    @assert length(is_participating_per_cell) == n_cells

    groups_per_block = Vector{Int32}[Int32[] for _ in 1:n_blocks]
    for block in 1:n_blocks, group in 1:n_groups
        if is_in_neighborhood_per_block_per_group[block, group]
            push!(groups_per_block[block], group)
        end
    end

    group_index_per_membership = Int32[]
    cell_index_per_membership = Int32[]
    for cell in 1:n_cells
        if !is_participating_per_cell[cell]
            continue
        end
        block = block_index_per_cell[cell]
        for group in groups_per_block[block]
            push!(group_index_per_membership, group)
            push!(cell_index_per_membership, cell)
        end
    end

    return sparse(
        group_index_per_membership,
        cell_index_per_membership,
        trues(length(group_index_per_membership)),
        n_groups,
        n_cells,
    )
end

# Correlate, per gene, each cell's log expression fraction against its reference's (metacell's) log expression fraction,
# over arbitrary cell groups, filling `correlation_per_gene_per_group` (rows indexed by the cell gene, prefilled with
# zeros). Each cell belongs to the groups given by `is_member_per_group_per_cell` (a group X cell boolean matrix, one
# CSC column per cell) and maps to a reference via `reference_index_per_cell`. This is a sparse-aware, gene-parallel
# equivalent of gathering each group's dense per-cell vectors and calling `zero_cor_between_vectors`: it walks each
# gene's cell column once, routes the nonzero ("active") cells to their groups, and folds the constant zero-UMI
# background (every such cell has log fraction `log2(regularization)`) into the Pearson sufficient statistics in closed
# form, using each group's cell count and its reference distribution. The result matches the dense correlation up to
# floating point (the sums are reassociated). Groups with fewer than `min_group_cells` cells are left as zero.
function sparse_cell_reference_correlation_per_gene_per_group!(  # UNTESTED
    correlation_per_gene_per_group::AbstractMatrix{Float32},
    is_member_per_group_per_cell::SparseMatrixCSC{Bool},
    sparse_UMIs_per_cell_per_gene::SparseMatrixCSC,
    total_UMIs_per_cell::AbstractVector{<:Integer},
    reference_index_per_cell::AbstractVector{<:Integer},
    UMIs_per_reference_per_gene::AbstractMatrix,
    total_UMIs_per_reference::AbstractVector{<:Integer},
    cell_gene_index_per_correlated_gene::AbstractVector{<:Integer},
    reference_gene_index_per_correlated_gene::AbstractVector{<:Integer},
    gene_fraction_regularization::AbstractFloat;
    min_group_cells::Integer = 2,
    name::AbstractString = "sparse_cell_reference_correlation_per_gene_per_group",
)::Nothing
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    n_groups = size(is_member_per_group_per_cell, 1)
    n_cells = size(is_member_per_group_per_cell, 2)
    n_references = length(total_UMIs_per_reference)
    n_correlated_genes = length(cell_gene_index_per_correlated_gene)
    @assert length(reference_gene_index_per_correlated_gene) == n_correlated_genes

    group_index_per_membership = rowvals(is_member_per_group_per_cell)

    # Per-group cell count and reference distribution: `count_per_reference_per_group` (references X groups) sums, for
    # each group, how many of its cells map to each reference; a group's Sy, Syy over the constant-per-reference y are
    # then a single CSC column walk. Duplicate (reference, group) pairs are summed by `sparse`.
    n_cells_per_group = zeros(Int, n_groups)
    reference_index_per_group_membership = Int32[]
    group_index_per_group_membership = Int32[]
    for cell in 1:n_cells
        reference_index = reference_index_per_cell[cell]
        for membership in nzrange(is_member_per_group_per_cell, cell)
            group_index = group_index_per_membership[membership]
            n_cells_per_group[group_index] += 1
            push!(reference_index_per_group_membership, reference_index)
            push!(group_index_per_group_membership, group_index)
        end
    end
    count_per_reference_per_group = sparse(
        reference_index_per_group_membership,
        group_index_per_group_membership,
        ones(Int32, length(reference_index_per_group_membership)),
        n_references,
        n_groups,
    )
    reference_index_per_count = rowvals(count_per_reference_per_group)
    count_per_count = nonzeros(count_per_reference_per_group)

    row_index_per_stored = rowvals(sparse_UMIs_per_cell_per_gene)
    UMIs_per_stored = nonzeros(sparse_UMIs_per_cell_per_gene)

    background_cell_log_fraction = Float64(log2(gene_fraction_regularization))

    active_count_per_group_per_worker = Vector{Int}[zeros(Int, n_groups) for _ in 1:max_worker_id(n_correlated_genes)]
    sum_cell_per_group_per_worker =
        Vector{Float64}[zeros(Float64, n_groups) for _ in 1:max_worker_id(n_correlated_genes)]
    sum_cell_squared_per_group_per_worker =
        Vector{Float64}[zeros(Float64, n_groups) for _ in 1:max_worker_id(n_correlated_genes)]
    sum_cell_reference_per_group_per_worker =
        Vector{Float64}[zeros(Float64, n_groups) for _ in 1:max_worker_id(n_correlated_genes)]
    sum_reference_per_group_per_worker =
        Vector{Float64}[zeros(Float64, n_groups) for _ in 1:max_worker_id(n_correlated_genes)]
    touched_groups_per_worker = Vector{Int}[Int[] for _ in 1:max_worker_id(n_correlated_genes)]
    reference_log_fraction_per_reference_per_worker =
        Vector{Float64}[zeros(Float64, n_references) for _ in 1:max_worker_id(n_correlated_genes)]
    UMIs_per_reference_reader_per_worker =
        new_column_reader_per_worker(UMIs_per_reference_per_gene; n_positions = n_correlated_genes)
    UMIs_per_reference_per_worker =
        undef_vectors_per_worker(eltype(UMIs_per_reference_per_gene), n_references, max_worker_id(n_correlated_genes))

    progress = DebugProgress(n_correlated_genes; group = :mcs_loops, desc = name)
    parallel_loop_wo_rng(1:n_correlated_genes; name, progress) do correlated_gene_index
        worker_id = current_worker_id(correlated_gene_index, n_correlated_genes)
        cell_gene_index = cell_gene_index_per_correlated_gene[correlated_gene_index]
        reference_gene_index = reference_gene_index_per_correlated_gene[correlated_gene_index]

        active_count_per_group = active_count_per_group_per_worker[worker_id]
        sum_cell_per_group = sum_cell_per_group_per_worker[worker_id]
        sum_cell_squared_per_group = sum_cell_squared_per_group_per_worker[worker_id]
        sum_cell_reference_per_group = sum_cell_reference_per_group_per_worker[worker_id]
        sum_reference_per_group = sum_reference_per_group_per_worker[worker_id]
        touched_groups = touched_groups_per_worker[worker_id]
        reference_log_fraction_per_reference = reference_log_fraction_per_reference_per_worker[worker_id]
        empty!(touched_groups)

        # The reference (metacell) log fraction of this gene is constant per reference.
        UMIs_per_reference = UMIs_per_reference_per_worker[worker_id]
        fill_dense_column!(
            UMIs_per_reference,
            read_column(UMIs_per_reference_reader_per_worker[worker_id], reference_gene_index),
        )
        @inbounds for reference_index in 1:n_references
            reference_log_fraction_per_reference[reference_index] = log2(
                UMIs_per_reference[reference_index] / total_UMIs_per_reference[reference_index] +
                gene_fraction_regularization,
            )
        end

        # Walk this gene's cell column once; route each active cell to its groups.
        @inbounds for stored_index in nzrange(sparse_UMIs_per_cell_per_gene, cell_gene_index)
            cell_UMIs = UMIs_per_stored[stored_index]
            if cell_UMIs <= 0
                continue
            end
            cell_index = row_index_per_stored[stored_index]
            reference_index = reference_index_per_cell[cell_index]
            if reference_index < 1  # A non-participating cell belongs to no group; skip (and avoid a zero reference).
                continue
            end
            cell_log_fraction = log2(cell_UMIs / total_UMIs_per_cell[cell_index] + gene_fraction_regularization)
            reference_log_fraction = reference_log_fraction_per_reference[reference_index]
            for membership in nzrange(is_member_per_group_per_cell, cell_index)
                group_index = group_index_per_membership[membership]
                if active_count_per_group[group_index] == 0
                    push!(touched_groups, group_index)
                end
                active_count_per_group[group_index] += 1
                sum_cell_per_group[group_index] += cell_log_fraction
                sum_cell_squared_per_group[group_index] += cell_log_fraction * cell_log_fraction
                sum_cell_reference_per_group[group_index] += cell_log_fraction * reference_log_fraction
                sum_reference_per_group[group_index] += reference_log_fraction
            end
        end

        # Finalize each touched group's Pearson correlation from the active sums plus the constant background, then
        # reset its scratch for the next gene on this thread.
        @inbounds for group_index in touched_groups
            n_group_cells = n_cells_per_group[group_index]
            active_count = active_count_per_group[group_index]
            if n_group_cells >= min_group_cells
                sum_reference = 0.0
                sum_reference_squared = 0.0
                for count_index in nzrange(count_per_reference_per_group, group_index)
                    reference_index = reference_index_per_count[count_index]
                    count = count_per_count[count_index]
                    reference_log_fraction = reference_log_fraction_per_reference[reference_index]
                    sum_reference += count * reference_log_fraction
                    sum_reference_squared += count * reference_log_fraction * reference_log_fraction
                end
                n_background_cells = n_group_cells - active_count
                sum_cell = background_cell_log_fraction * n_background_cells + sum_cell_per_group[group_index]
                sum_cell_squared =
                    background_cell_log_fraction * background_cell_log_fraction * n_background_cells +
                    sum_cell_squared_per_group[group_index]
                sum_cell_reference =
                    sum_cell_reference_per_group[group_index] +
                    background_cell_log_fraction * (sum_reference - sum_reference_per_group[group_index])
                cell_variance = n_group_cells * sum_cell_squared - sum_cell * sum_cell
                reference_variance = n_group_cells * sum_reference_squared - sum_reference * sum_reference
                # var >= 0 mathematically (equality iff constant); a relative guard rejects the floating point residual
                # of constant data (matching a two-pass zero correlation).
                if cell_variance > 1e-9 * n_group_cells * sum_cell_squared &&
                   reference_variance > 1e-9 * n_group_cells * sum_reference_squared
                    correlation_per_gene_per_group[cell_gene_index, group_index] =
                        (n_group_cells * sum_cell_reference - sum_cell * sum_reference) /
                        sqrt(cell_variance * reference_variance)
                end
            end
            active_count_per_group[group_index] = 0
            sum_cell_per_group[group_index] = 0.0
            sum_cell_squared_per_group[group_index] = 0.0
            sum_cell_reference_per_group[group_index] = 0.0
            sum_reference_per_group[group_index] = 0.0
        end
        return nothing
    end

    return nothing
end

# Correlate, per gene, each cell's log expression fraction against its own metacell's *punctuated* (leave-one-out) log
# expression fraction, over each target block's neighborhood, filling `correlation_per_gene_per_block` (rows indexed by
# the gene, prefilled with zeros). Punctuation - `(metacell_UMIs - cell_UMIs) / (metacell_total - cell_total)` - makes
# the metacell fraction vary per cell, so the constant-per-reference background collapse of
# `sparse_cell_reference_correlation_per_gene_per_group!` does not apply. Instead this exploits that each cell's `x` and
# `y` are per-(cell, gene) - independent of the target block - and each target block's neighborhood is a union of whole
# own blocks (a cell is in block `b`'s neighborhood iff its own block is in `b`'s neighborhood). So it computes each
# participating cell's `(x, y)` once per gene, accumulates the Pearson sufficient statistics per own block, then
# combines each target block's neighborhood own blocks - exact, and far cheaper than gathering each block's dense
# vectors. A cell participates iff `own_block_index_per_cell[cell] > 0`. Two numeric guards keep the one-pass sufficient
# statistics stable: the log fractions are shifted by `log2(regularization)` (so zero-UMI background cells contribute
# exactly 0), and a relative-variance guard rejects the floating point residual of constant data (matching a two-pass
# zero correlation). Target blocks with fewer than `min_block_cells` neighborhood cells are left as zero. When
# `is_punctuated_per_cell` is given, a cell's metacell fraction is punctuated only where its flag is set (elsewhere it
# uses the plain `metacell_UMIs / metacell_total`), so `metacell_index_per_cell` need not be the cell's own metacell.
function own_block_punctuated_correlation_per_gene_per_block!(  # UNTESTED
    correlation_per_gene_per_block::AbstractMatrix{Float32},
    own_block_index_per_cell::AbstractVector{<:Integer},
    is_in_neighborhood_per_own_block_per_target_block::Union{AbstractMatrix{Bool}, BitMatrix},
    sparse_UMIs_per_cell_per_gene::SparseMatrixCSC,
    total_UMIs_per_cell::AbstractVector{<:Integer},
    metacell_index_per_cell::AbstractVector{<:Integer},
    UMIs_per_metacell_per_gene::AbstractMatrix,
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    gene_index_per_correlated_gene::AbstractVector{<:Integer},
    gene_fraction_regularization::AbstractFloat;
    is_punctuated_per_cell::Maybe{Union{AbstractVector{Bool}, BitVector}} = nothing,
    min_block_cells::Integer = 2,
    name::AbstractString = "own_block_punctuated_correlation_per_gene_per_block",
)::Nothing
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    n_cells = length(own_block_index_per_cell)
    n_own_blocks, n_target_blocks = size(is_in_neighborhood_per_own_block_per_target_block)
    n_correlated_genes = length(gene_index_per_correlated_gene)
    background_log_fraction = Float64(log2(gene_fraction_regularization))

    own_blocks_per_target_block = Vector{Int}[
        findall(@view is_in_neighborhood_per_own_block_per_target_block[:, target]) for target in 1:n_target_blocks
    ]
    participating_cell_indices = findall(>(0), own_block_index_per_cell)

    row_index_per_stored = rowvals(sparse_UMIs_per_cell_per_gene)
    UMIs_per_stored = nonzeros(sparse_UMIs_per_cell_per_gene)

    gene_UMIs_per_cell_per_worker =
        filled_vectors_per_worker(zero(eltype(UMIs_per_stored)), n_cells, max_worker_id(n_correlated_genes))
    sum_cell_per_own_block_per_worker =
        Vector{Float64}[zeros(Float64, n_own_blocks) for _ in 1:max_worker_id(n_correlated_genes)]
    sum_cell_squared_per_own_block_per_worker =
        Vector{Float64}[zeros(Float64, n_own_blocks) for _ in 1:max_worker_id(n_correlated_genes)]
    sum_metacell_per_own_block_per_worker =
        Vector{Float64}[zeros(Float64, n_own_blocks) for _ in 1:max_worker_id(n_correlated_genes)]
    sum_metacell_squared_per_own_block_per_worker =
        Vector{Float64}[zeros(Float64, n_own_blocks) for _ in 1:max_worker_id(n_correlated_genes)]
    sum_cell_metacell_per_own_block_per_worker =
        Vector{Float64}[zeros(Float64, n_own_blocks) for _ in 1:max_worker_id(n_correlated_genes)]
    n_cells_per_own_block_per_worker =
        Vector{Int}[zeros(Int, n_own_blocks) for _ in 1:max_worker_id(n_correlated_genes)]
    UMIs_per_metacell_reader_per_worker =
        new_column_reader_per_worker(UMIs_per_metacell_per_gene; n_positions = n_correlated_genes)
    UMIs_per_metacell_per_worker = undef_vectors_per_worker(
        eltype(UMIs_per_metacell_per_gene),
        size(UMIs_per_metacell_per_gene, 1),
        max_worker_id(n_correlated_genes),
    )

    progress = DebugProgress(n_correlated_genes; group = :mcs_loops, desc = name)
    parallel_loop_wo_rng(1:n_correlated_genes; name, progress) do correlated_gene_index
        worker_id = current_worker_id(correlated_gene_index, n_correlated_genes)
        gene_index = gene_index_per_correlated_gene[correlated_gene_index]
        gene_UMIs_per_cell = gene_UMIs_per_cell_per_worker[worker_id]
        UMIs_per_metacell = UMIs_per_metacell_per_worker[worker_id]
        fill_dense_column!(UMIs_per_metacell, read_column(UMIs_per_metacell_reader_per_worker[worker_id], gene_index))
        sum_cell = sum_cell_per_own_block_per_worker[worker_id]
        sum_cell_squared = sum_cell_squared_per_own_block_per_worker[worker_id]
        sum_metacell = sum_metacell_per_own_block_per_worker[worker_id]
        sum_metacell_squared = sum_metacell_squared_per_own_block_per_worker[worker_id]
        sum_cell_metacell = sum_cell_metacell_per_own_block_per_worker[worker_id]
        n_cells_per_own_block = n_cells_per_own_block_per_worker[worker_id]
        fill!(sum_cell, 0.0)
        fill!(sum_cell_squared, 0.0)
        fill!(sum_metacell, 0.0)
        fill!(sum_metacell_squared, 0.0)
        fill!(sum_cell_metacell, 0.0)
        fill!(n_cells_per_own_block, 0)

        @inbounds for stored_index in nzrange(sparse_UMIs_per_cell_per_gene, gene_index)
            gene_UMIs_per_cell[row_index_per_stored[stored_index]] = UMIs_per_stored[stored_index]
        end

        # Accumulate each participating cell's Pearson sufficient statistics into its own block.
        @inbounds for cell_index in participating_cell_indices
            metacell_index = metacell_index_per_cell[cell_index]
            if metacell_index < 1
                continue
            end
            own_block = own_block_index_per_cell[cell_index]
            cell_total_UMIs = total_UMIs_per_cell[cell_index]
            cell_UMIs = gene_UMIs_per_cell[cell_index]
            metacell_UMIs = UMIs_per_metacell[metacell_index]
            cell_log_fraction =
                log2(cell_UMIs / cell_total_UMIs + gene_fraction_regularization) - background_log_fraction
            if is_punctuated_per_cell === nothing || is_punctuated_per_cell[cell_index]
                @assert total_UMIs_per_metacell[metacell_index] > cell_total_UMIs  # The metacell has other cells.
                metacell_log_fraction =
                    log2(
                        (metacell_UMIs - cell_UMIs) / (total_UMIs_per_metacell[metacell_index] - cell_total_UMIs) +
                        gene_fraction_regularization,
                    ) - background_log_fraction
            else
                metacell_log_fraction =
                    log2(metacell_UMIs / total_UMIs_per_metacell[metacell_index] + gene_fraction_regularization) -
                    background_log_fraction
            end
            sum_cell[own_block] += cell_log_fraction
            sum_cell_squared[own_block] += cell_log_fraction * cell_log_fraction
            sum_metacell[own_block] += metacell_log_fraction
            sum_metacell_squared[own_block] += metacell_log_fraction * metacell_log_fraction
            sum_cell_metacell[own_block] += cell_log_fraction * metacell_log_fraction
            n_cells_per_own_block[own_block] += 1
        end

        # Combine each target block's neighborhood own blocks and finalize the Pearson correlation.
        @inbounds for target_block in 1:n_target_blocks
            combined_cell = 0.0
            combined_cell_squared = 0.0
            combined_metacell = 0.0
            combined_metacell_squared = 0.0
            combined_cell_metacell = 0.0
            combined_n_cells = 0
            for own_block in own_blocks_per_target_block[target_block]
                combined_cell += sum_cell[own_block]
                combined_cell_squared += sum_cell_squared[own_block]
                combined_metacell += sum_metacell[own_block]
                combined_metacell_squared += sum_metacell_squared[own_block]
                combined_cell_metacell += sum_cell_metacell[own_block]
                combined_n_cells += n_cells_per_own_block[own_block]
            end
            if combined_n_cells >= min_block_cells
                cell_variance = combined_n_cells * combined_cell_squared - combined_cell * combined_cell
                metacell_variance = combined_n_cells * combined_metacell_squared - combined_metacell * combined_metacell
                if cell_variance > 1e-9 * combined_n_cells * combined_cell_squared &&
                   metacell_variance > 1e-9 * combined_n_cells * combined_metacell_squared
                    correlation_per_gene_per_block[gene_index, target_block] =
                        (combined_n_cells * combined_cell_metacell - combined_cell * combined_metacell) /
                        sqrt(cell_variance * metacell_variance)
                end
            end
        end

        @inbounds for stored_index in nzrange(sparse_UMIs_per_cell_per_gene, gene_index)
            gene_UMIs_per_cell[row_index_per_stored[stored_index]] = 0
        end
        return nothing
    end

    return nothing
end

# Set `UMIs_per_position` to the sums of the UMIs of the cell `cell_index` (a column of `UMIs_per_gene_per_cell`) per
# position of its genes in `position_per_gene`. A gene whose position is zero isn't summed.
@inline function sum_cell_UMIs_per_position!(
    UMIs_per_position::AbstractVector{<:Unsigned},
    UMIs_per_gene_per_cell::SparseMatrixCSC{<:Integer},
    position_per_gene::AbstractVector{<:Integer},
    cell_index::Integer,
)::Nothing
    fill!(UMIs_per_position, 0)
    add_cell_UMIs_per_position!(UMIs_per_position, UMIs_per_gene_per_cell, position_per_gene, cell_index)
    return nothing
end

# Add to `UMIs_per_position` the UMIs of the cell `cell_index` (a column of `UMIs_per_gene_per_cell`) per position of
# its genes in `position_per_gene`. A gene whose position is zero isn't added.
@inline function add_cell_UMIs_per_position!(
    UMIs_per_position::AbstractVector{<:Unsigned},
    UMIs_per_gene_per_cell::SparseMatrixCSC{<:Integer},
    position_per_gene::AbstractVector{<:Integer},
    cell_index::Integer,
)::Nothing
    gene_index_per_stored = rowvals(UMIs_per_gene_per_cell)
    UMIs_per_stored = nonzeros(UMIs_per_gene_per_cell)
    @inbounds for stored_index in nzrange(UMIs_per_gene_per_cell, cell_index)
        position = position_per_gene[gene_index_per_stored[stored_index]]
        if position > 0
            UMIs_per_position[position] += UMIs_per_stored[stored_index]
        end
    end
    return nothing
end

# Set the `dense_values` to the values of a `column`. Only the stored values of a sparse column are visited.
function fill_dense_column!(dense_values::AbstractVector, column::SparseArrays.SparseVectorUnion)::Nothing
    fill!(dense_values, 0)
    @inbounds for (index, value) in zip(SparseArrays.nonzeroinds(column), nonzeros(column))
        dense_values[index] = value
    end
    return nothing
end

function fill_dense_column!(dense_values::AbstractVector, column::AbstractVector)::Nothing
    dense_values .= column
    return nothing
end

# The regularized log2 of the fraction of some `UMIs` out of `total_UMIs`. The arithmetic is in `Float32`. The types are
# `Real` because `@turbo` calls this with SIMD vectors. The `@fastmath` gives `@turbo` the same fast SIMD `log2` it uses
# for an inline `log2`; outside `@turbo` it is Base's `log2`.
@inline function regularized_log_fraction(UMIs::Real, total_UMIs::Real, regularization::Real)::Real  # UNTESTED
    return @fastmath log2(Float32(UMIs) / Float32(total_UMIs) + Float32(regularization))
end

end  # module
