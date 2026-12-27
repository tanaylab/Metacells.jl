"""
Do simple per-cell analysis.
"""
module AnalyzeCells

export compute_vector_of_is_base_outlier_per_cell!
export compute_vector_of_metacell_per_cell_by_absorption!
export compute_vector_of_total_UMIs_per_cell!
export own_block_punctuated_correlation_per_gene_per_block!
export own_block_reference_correlation_per_gene_per_block!

using Base.Threads
using DataAxesFormats
using SparseArrays
using StatsBase
using TanayLabUtilities

using ..Contracts

import SparseArrays.AbstractSparseMatrixCSC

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
) function compute_vector_of_total_UMIs_per_cell!(  # NOT COMPILED
    daf::DafWriter;
    overwrite::Bool = false,
)::Nothing
    stored_total_UMIs_per_cell = daf["@ gene [ ! is_excluded ] @ cell :: UMIs >- Sum type UInt32"]
    stored_is_excluded_per_cell = get_vector(daf, "cell", "is_excluded"; default = false)
    @barrier daf::DafWriter begin
        total_UMIs_per_cell = stored_total_UMIs_per_cell.array
        is_excluded_per_cell = stored_is_excluded_per_cell.array
        @assert all(
            cell_index -> is_excluded_per_cell[cell_index] || total_UMIs_per_cell[cell_index] > 0,
            eachindex(total_UMIs_per_cell),
        ) "a non-excluded cell has no UMIs"
        set_vector!(daf, "cell", "total_UMIs", total_UMIs_per_cell; overwrite)
        @debug "Mean (included) UMIs per cell: $(mean(total_UMIs_per_cell))" _group = :mcs_results
    end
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
    n_cells = axis_length(metacells_daf, "cell")
    stored_metacell_per_cell = get_vector(metacells_daf, "cell", "metacell")
    @barrier cells_daf::DafWriter begin
        is_base_outlier_per_cell = bestify(isempty.(plain_array(stored_metacell_per_cell)))
        set_vector!(cells_daf, "cell", "is_base_outlier", is_base_outlier_per_cell; overwrite)
        @debug "Base outlier cells: $(sum(is_base_outlier_per_cell)) out of $(n_cells)" _group = :mcs_results
    end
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
    stored_is_excluded_per_full_cell = get_vector(full_daf, "cell", "is_excluded")
    stored_is_base_outlier_per_full_cell = get_vector(full_daf, "cell", "is_base_outlier")
    stored_is_deviant_per_full_cell = get_vector(full_daf, "cell", "is_deviant")
    stored_projected_metacell_per_full_cell = get_vector(full_daf, "cell", "projected_metacell")
    stored_metacell_per_focus_cell = get_vector(focus_daf, "cell", "metacell")
    full_cell_index_per_focus_cell = axis_indices(full_daf, "cell", axis_vector(focus_daf, "cell"))
    name_per_metacell = axis_vector(full_daf, "metacell")
    projected_metacell_index_per_full_cell =
        axis_indices(full_daf, "metacell", stored_projected_metacell_per_full_cell; allow_empty = true)
    metacell_index_per_focus_cell =
        axis_indices(full_daf, "metacell", stored_metacell_per_focus_cell; allow_empty = true)

    @barrier full_daf::DafWriter begin
        is_excluded_per_full_cell = densify(stored_is_excluded_per_full_cell.array)
        is_base_outlier_per_full_cell = densify(stored_is_base_outlier_per_full_cell.array)
        is_deviant_per_full_cell = densify(stored_is_deviant_per_full_cell.array)
        is_projected_per_full_cell = projected_metacell_index_per_full_cell .> 0
        @assert !any(is_projected_per_full_cell .& is_excluded_per_full_cell) (
            "an excluded cell has a projected metacell"
        )

        is_kept_per_focus_cell = metacell_index_per_focus_cell .> 0
        full_cell_index_per_kept_cell = full_cell_index_per_focus_cell[is_kept_per_focus_cell]

        n_full_cells = length(is_excluded_per_full_cell)
        is_kept_per_full_cell = zeros(Bool, n_full_cells)
        is_kept_per_full_cell[full_cell_index_per_kept_cell] .= true
        @assert !any(is_kept_per_full_cell .& is_excluded_per_full_cell) "an excluded cell has a focus metacell"

        is_refused_per_full_cell =
            is_excluded_per_full_cell .| is_base_outlier_per_full_cell .| is_deviant_per_full_cell
        is_absorbed_per_full_cell = .!is_kept_per_full_cell .& .!is_refused_per_full_cell
        @assert all(is_projected_per_full_cell[is_absorbed_per_full_cell]) "a cell to absorb has no projected metacell"

        metacell_index_per_full_cell = ifelse.(
            is_absorbed_per_full_cell,
            projected_metacell_index_per_full_cell,
            zero(eltype(projected_metacell_index_per_full_cell)),
        )
        metacell_index_per_full_cell[full_cell_index_per_kept_cell] .=
            metacell_index_per_focus_cell[is_kept_per_focus_cell]

        metacell_per_full_cell = AbstractString[
            metacell_index == 0 ? "" : name_per_metacell[metacell_index] for
            metacell_index in metacell_index_per_full_cell
        ]
        set_vector!(full_daf, "cell", "metacell", metacell_per_full_cell; overwrite)

        is_left_per_full_cell = .!is_kept_per_full_cell .& .!is_absorbed_per_full_cell
        n_excluded_cells = sum(is_left_per_full_cell .& is_excluded_per_full_cell)
        n_base_outlier_cells =
            sum(is_left_per_full_cell .& .!is_excluded_per_full_cell .& is_base_outlier_per_full_cell)
        n_deviant_cells = sum(is_left_per_full_cell) - n_excluded_cells - n_base_outlier_cells
        @debug (
            "Kept cells: $(length(full_cell_index_per_kept_cell)) absorbed: $(sum(is_absorbed_per_full_cell))" *
            " deviant: $(n_deviant_cells) base outliers: $(n_base_outlier_cells) excluded: $(n_excluded_cells)" *
            " out of $(n_full_cells)"
        ) _group = :mcs_results
    end
    return nothing
end

# The Pearson sufficient statistics of the cell and metacell log fractions (shifted so zero UMIs give zero), per
# correlated gene position and block.
struct CorrelationSums
    sum_cell::Matrix{Float64}
    sum_cell_squared::Matrix{Float64}
    sum_metacell::Matrix{Float64}
    sum_metacell_squared::Matrix{Float64}
    sum_cell_metacell::Matrix{Float64}
end

function CorrelationSums(n_positions::Integer, n_blocks::Integer)::CorrelationSums
    return CorrelationSums((zeros(Float64, n_positions, n_blocks) for _ in 1:5)...)
end

# The correlated genes of one cell in one band which have UMIs in the cell or in its metacell. Each item first holds
# the gene's position and its UMIs in the cell and in the metacell, then the shifted log fractions of these UMIs. There
# is room for one more item than the band's positions. The `cell_UMIs_per_slot` hold the cell's UMIs of each position
# of the band while its items are gathered, and are zero otherwise. Their last slot takes the genes that aren't
# correlated.
struct LogFractionItems
    position_per_item::Vector{Int}
    cell_value_per_item::Vector{Float32}
    metacell_value_per_item::Vector{Float32}
    cell_UMIs_per_slot::Vector{UInt32}
end

# Correlate, per gene, each cell's log expression fraction against its own metacell's *punctuated* (leave-one-out) log
# expression fraction, over each target block's neighborhood, filling `correlation_per_gene_per_block` (rows indexed by
# the gene, prefilled with zeros). Punctuation - `(metacell_UMIs - cell_UMIs) / (metacell_total - cell_total)` - makes
# the metacell fraction vary per cell, so the closed-form sums of the metacell fractions of
# `own_block_reference_correlation_per_gene_per_block!` don't apply. Instead this exploits that each cell's `x` and
# `y` are per-(cell, gene) - independent of the target block - and each target block's neighborhood is a union of whole
# own blocks (a cell is in block `b`'s neighborhood iff its own block is in `b`'s neighborhood). So it accumulates the
# Pearson sufficient statistics per gene and own block, then combines each target block's neighborhood own blocks.
#
# The gene X cell UMIs (as stored, lazy or not) are read once by `sweep_columns_in_bands`, and the gene X metacell UMIs
# as stored. The log fractions are shifted by the log fraction of zero UMIs, so a gene with no UMIs in the cell nor in
# its metacell contributes exactly 0, and only the genes with UMIs in either are visited. A cell participates iff it has
# an own block and a metacell. A relative-variance guard rejects the floating point residual of constant data
# (matching a two-pass zero correlation). Target blocks with fewer than `min_block_cells` neighborhood cells are left
# as zero. When `is_punctuated_per_cell` is given, a cell's metacell fraction is punctuated only where its flag is set
# (elsewhere it uses the plain `metacell_UMIs / metacell_total`), so `metacell_index_per_cell` need not be the cell's
# own metacell.
function own_block_punctuated_correlation_per_gene_per_block!(
    correlation_per_gene_per_block::AbstractMatrix{Float32},
    own_block_index_per_cell::AbstractVector{<:Integer},
    is_in_neighborhood_per_own_block_per_target_block::Union{AbstractMatrix{Bool}, BitMatrix},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    metacell_index_per_cell::AbstractVector{<:Integer},
    UMIs_per_gene_per_metacell::AbstractMatrix{<:Integer},
    total_UMIs_per_metacell::AbstractVector{<:Integer},
    gene_index_per_correlated_gene::AbstractVector{<:Integer},
    gene_fraction_regularization::AbstractFloat;
    is_punctuated_per_cell::Maybe{Union{AbstractVector{Bool}, BitVector}} = nothing,
    min_block_cells::Integer = 2,
    name::AbstractString = "own_block_punctuated_correlation_per_gene_per_block",
)::Nothing
    n_genes, n_cells = size(UMIs_per_gene_per_cell)
    n_own_blocks = size(is_in_neighborhood_per_own_block_per_target_block, 1)
    @assert length(own_block_index_per_cell) == n_cells
    @assert size(UMIs_per_gene_per_metacell, 1) == n_genes
    regularization = Float64(gene_fraction_regularization)

    _, gene_index_per_position, position_per_gene = correlated_gene_positions(gene_index_per_correlated_gene, n_genes)
    n_positions = length(gene_index_per_position)

    plain_UMIs_per_gene_per_metacell = plain_array(UMIs_per_gene_per_metacell)
    weight_per_gene = correlated_gene_weights(plain_UMIs_per_gene_per_metacell, position_per_gene)
    rows_per_band = split_rows_into_bands(weight_per_gene, max_concurrent_workers())
    positions_per_band = positions_per_band_of(gene_index_per_position, rows_per_band)
    metacell_entries = metacell_entries_per_band(plain_UMIs_per_gene_per_metacell, rows_per_band)

    participating_cell_indices, n_cells_per_own_block =
        participating_cells(own_block_index_per_cell, metacell_index_per_cell, n_own_blocks)

    sums = CorrelationSums(n_positions, n_own_blocks)
    items_per_band = log_fraction_items_per_band(positions_per_band)
    background = regularized_log_fraction(0, 1, regularization)
    # The bands read the cells' total UMIs in cell order, so a memory-mapped vector is first read by all workers.
    touch_mapped_pages(total_UMIs_per_cell)
    sweep_columns_in_bands(
        UMIs_per_gene_per_cell;
        rows_per_band,
        columns = participating_cell_indices,
        name,
    ) do band_index, cell_index, row_index_per_entry, value_per_entry, entries
        metacell_index = metacell_index_per_cell[cell_index]
        cell_total = Float64(total_UMIs_per_cell[cell_index])
        metacell_total = Float64(total_UMIs_per_metacell[metacell_index])
        is_punctuated = is_punctuated_per_cell === nothing || is_punctuated_per_cell[cell_index]
        if is_punctuated
            @assert metacell_total > cell_total  # The metacell has other cells.
        end
        accumulate_punctuated_cell!(
            sums,
            items_per_band[band_index],
            metacell_entries,
            positions_per_band[band_index],
            gene_index_per_position,
            position_per_gene,
            band_index,
            own_block_index_per_cell[cell_index],
            metacell_index,
            row_index_per_entry,
            value_per_entry,
            entries,
            cell_total,
            is_punctuated ? metacell_total - cell_total : metacell_total,
            is_punctuated,
            regularization,
            background,
        )
        return nothing
    end

    combine_correlation_sums!(
        _ -> nothing,
        correlation_per_gene_per_block,
        sums,
        positions_per_band,
        gene_index_per_position,
        is_in_neighborhood_per_own_block_per_target_block,
        n_cells_per_own_block,
        min_block_cells,
        name,
    )
    return nothing
end

# The correlated genes in gene order (so each band sums a contiguous range of them), as the order that sorts them, their
# indices, and the position of each gene among them (zero for the other genes).
function correlated_gene_positions(
    gene_index_per_correlated_gene::AbstractVector{<:Integer},
    n_genes::Integer,
)::Tuple{Vector{Int}, Vector{Int}, Vector{Int}}
    order = sortperm(gene_index_per_correlated_gene)
    gene_index_per_position = Vector{Int}(gene_index_per_correlated_gene[order])
    n_positions = length(gene_index_per_position)
    @assert all(position -> gene_index_per_position[position - 1] < gene_index_per_position[position], 2:n_positions)
    position_per_gene = zeros(Int, n_genes)
    position_per_gene[gene_index_per_position] .= 1:n_positions
    return (order, gene_index_per_position, position_per_gene)
end

# The positions of the correlated genes of each band.
function positions_per_band_of(
    gene_index_per_position::AbstractVector{<:Integer},
    rows_per_band::AbstractVector{<:AbstractUnitRange{<:Integer}},
)::Vector{UnitRange{Int}}
    return UnitRange{Int}[
        searchsortedfirst(gene_index_per_position, first(rows)):searchsortedlast(gene_index_per_position, last(rows))
        for rows in rows_per_band
    ]
end

# The cells which have an own block and a reference (metacell), in order, and the number of these cells in each own
# block.
function participating_cells(
    own_block_index_per_cell::AbstractVector{<:Integer},
    reference_index_per_cell::AbstractVector{<:Integer},
    n_own_blocks::Integer,
)::Tuple{Vector{Int}, Vector{Int}}
    participating_cell_indices = findall(
        cell_index -> own_block_index_per_cell[cell_index] > 0 && reference_index_per_cell[cell_index] > 0,
        1:length(own_block_index_per_cell),
    )
    n_cells_per_own_block = zeros(Int, n_own_blocks)
    for cell_index in participating_cell_indices
        n_cells_per_own_block[own_block_index_per_cell[cell_index]] += 1
    end
    return (participating_cell_indices, n_cells_per_own_block)
end

# The number of cells in each target block's neighborhood, counting the cells which have an own block (a cell is in a
# target block's neighborhood iff its own block is).
function n_neighborhood_cells_per_target_block(
    own_block_index_per_cell::AbstractVector{<:Integer},
    is_in_neighborhood_per_own_block_per_target_block::Union{AbstractMatrix{Bool}, BitMatrix},
)::Vector{Int}
    n_own_blocks, n_target_blocks = size(is_in_neighborhood_per_own_block_per_target_block)
    n_cells_per_own_block = zeros(Int, n_own_blocks)
    for own_block in own_block_index_per_cell
        if own_block > 0
            n_cells_per_own_block[own_block] += 1
        end
    end
    n_cells_per_target_block = zeros(Int, n_target_blocks)
    for target_block in 1:n_target_blocks, own_block in 1:n_own_blocks
        if is_in_neighborhood_per_own_block_per_target_block[own_block, target_block]
            n_cells_per_target_block[target_block] += n_cells_per_own_block[own_block]
        end
    end
    return n_cells_per_target_block
end

# Combine the sums of each target block's neighborhood own blocks and set the correlations, in a loop over the bands.
# Each band first calls `prepare_band(band_index)`.
function combine_correlation_sums!(
    prepare_band::Function,
    correlation_per_gene_per_block::AbstractMatrix{Float32},
    sums::CorrelationSums,
    positions_per_band::AbstractVector{<:AbstractUnitRange{<:Integer}},
    gene_index_per_position::AbstractVector{<:Integer},
    is_in_neighborhood_per_own_block_per_target_block::Union{AbstractMatrix{Bool}, BitMatrix},
    n_cells_per_own_block::AbstractVector{<:Integer},
    min_block_cells::Integer,
    name::AbstractString,
)::Nothing
    n_target_blocks = size(is_in_neighborhood_per_own_block_per_target_block, 2)
    own_blocks_per_target_block = Vector{Int}[
        findall(@view is_in_neighborhood_per_own_block_per_target_block[:, target_block]) for
        target_block in 1:n_target_blocks
    ]
    n_cells_per_target_block = Int[
        sum(n_cells_per_own_block[own_blocks_per_target_block[target_block]]; init = 0) for
        target_block in 1:n_target_blocks
    ]
    combined_sums_per_band = CorrelationSums[CorrelationSums(length(positions), 1) for positions in positions_per_band]
    parallel_loop_wo_rng(1:length(positions_per_band); name = "$(name).combine") do band_index
        prepare_band(band_index)
        combine_correlation_band!(
            correlation_per_gene_per_block,
            combined_sums_per_band[band_index],
            sums,
            positions_per_band[band_index],
            gene_index_per_position,
            own_blocks_per_target_block,
            n_cells_per_target_block,
            min_block_cells,
        )
        return nothing
    end
    return nothing
end

# The weight of each gene for splitting the genes into bands: its stored metacell entries if it is correlated (the work
# of a band is a walk over these and the cells' entries), and zero otherwise.
function correlated_gene_weights(
    UMIs_per_gene_per_metacell::SparseMatrixCSC,
    position_per_gene::AbstractVector{<:Integer},
)::Vector{Int}
    weight_per_gene = zeros(Int, length(position_per_gene))
    @inbounds for gene_index in rowvals(UMIs_per_gene_per_metacell)
        weight_per_gene[gene_index] += 1
    end
    @inbounds for (gene_index, position) in enumerate(position_per_gene)
        if position == 0
            weight_per_gene[gene_index] = 0
        end
    end
    return weight_per_gene
end

function correlated_gene_weights(::AbstractMatrix, position_per_gene::AbstractVector{<:Integer})::Vector{Int}
    return Int[position > 0 ? 1 : 0 for position in position_per_gene]
end

# The UMIs of the metacells in a form each band walks: for sparse UMIs, the first stored entry of each band in each
# metacell (`first_entry_per_band_per_metacell[band_index, metacell_index]`, with an extra row past the last band).
# Dense UMIs are read as they are.
function metacell_entries_per_band(
    UMIs_per_gene_per_metacell::SparseMatrixCSC,
    rows_per_band::AbstractVector{<:AbstractUnitRange{<:Integer}},
)::NamedTuple
    n_bands = length(rows_per_band)
    n_metacells = size(UMIs_per_gene_per_metacell, 2)
    colptr = SparseArrays.getcolptr(UMIs_per_gene_per_metacell)
    gene_index_per_entry = rowvals(UMIs_per_gene_per_metacell)
    first_entry_per_band_per_metacell = Matrix{Int}(undef, n_bands + 1, n_metacells)
    for metacell_index in 1:n_metacells
        metacell_entries = Int(colptr[metacell_index]):(Int(colptr[metacell_index + 1]) - 1)
        for band_index in 1:n_bands
            first_entry_per_band_per_metacell[band_index, metacell_index] =
                first(metacell_entries) - 1 +
                searchsortedfirst(view(gene_index_per_entry, metacell_entries), first(rows_per_band[band_index]))
        end
        first_entry_per_band_per_metacell[n_bands + 1, metacell_index] = last(metacell_entries) + 1
    end
    return (
        gene_index_per_entry = gene_index_per_entry,
        UMIs_per_entry = nonzeros(UMIs_per_gene_per_metacell),
        first_entry_per_band_per_metacell = first_entry_per_band_per_metacell,
    )
end

function metacell_entries_per_band(
    UMIs_per_gene_per_metacell::AbstractMatrix,
    ::AbstractVector{<:AbstractUnitRange{<:Integer}},
)::AbstractMatrix
    return UMIs_per_gene_per_metacell
end

# Add the log fractions of a cell and its metacell to the sums of the cell's own block, for each correlated gene of the
# band where either has UMIs (where both have none, both log fractions are zero). The cell's entries of the band are
# `entries` of `row_index_per_entry` and `value_per_entry`. The band's `items` hold the genes until their log fractions
# are added. The metacell's entries are walked without branches: the item of a gene that isn't correlated is written
# and then overwritten.
function accumulate_punctuated_cell!(
    sums::CorrelationSums,
    items::LogFractionItems,
    metacell_entries::NamedTuple,
    positions::AbstractUnitRange{<:Integer},
    ::AbstractVector{<:Integer},
    position_per_gene::AbstractVector{<:Integer},
    band_index::Integer,
    own_block::Integer,
    metacell_index::Integer,
    row_index_per_entry::AbstractVector{<:Integer},
    value_per_entry::AbstractVector{<:Integer},
    entries::AbstractUnitRange{<:Integer},
    cell_total::Float64,
    metacell_denominator::Float64,
    is_punctuated::Bool,
    regularization::Float64,
    background::Float32,
)::Nothing
    cell_UMIs_per_slot = items.cell_UMIs_per_slot
    slot_offset = first(positions) - 1
    other_slot = length(cell_UMIs_per_slot)

    @inbounds for cell_entry in entries
        position = position_per_gene[row_index_per_entry[cell_entry]]
        cell_UMIs_per_slot[ifelse(position > 0, position - slot_offset, other_slot)] = value_per_entry[cell_entry]
    end

    metacell_gene_index_per_entry = metacell_entries.gene_index_per_entry
    metacell_UMIs_per_entry = metacell_entries.UMIs_per_entry
    first_metacell_entry = metacell_entries.first_entry_per_band_per_metacell[band_index, metacell_index]
    last_metacell_entry = metacell_entries.first_entry_per_band_per_metacell[band_index + 1, metacell_index] - 1
    n_items = 0
    @inbounds for metacell_entry in first_metacell_entry:last_metacell_entry
        position = position_per_gene[metacell_gene_index_per_entry[metacell_entry]]
        slot = ifelse(position > 0, position - slot_offset, other_slot)
        cell_UMIs = Int(cell_UMIs_per_slot[slot])
        cell_UMIs_per_slot[slot] = 0
        metacell_UMIs = Int(metacell_UMIs_per_entry[metacell_entry])
        item = n_items + 1
        items.position_per_item[item] = position
        items.cell_value_per_item[item] = cell_UMIs
        items.metacell_value_per_item[item] = ifelse(is_punctuated, metacell_UMIs - cell_UMIs, metacell_UMIs)
        n_items += Int(position > 0)
    end

    # The correlated genes which have UMIs in the cell but not in the metacell.
    @inbounds for cell_entry in entries
        position = position_per_gene[row_index_per_entry[cell_entry]]
        if position > 0
            slot = position - slot_offset
            if cell_UMIs_per_slot[slot] > 0
                n_items += 1
                items.position_per_item[n_items] = position
                items.cell_value_per_item[n_items] = cell_UMIs_per_slot[slot]
                items.metacell_value_per_item[n_items] = 0
                cell_UMIs_per_slot[slot] = 0
            end
        end
    end
    @inbounds cell_UMIs_per_slot[other_slot] = 0

    compute_shifted_log_fractions!(items, n_items, cell_total, metacell_denominator, regularization, background)
    add_log_fraction_items!(sums, items, n_items, own_block)
    return nothing
end

function accumulate_punctuated_cell!(
    sums::CorrelationSums,
    items::LogFractionItems,
    UMIs_per_gene_per_metacell::AbstractMatrix,
    positions::AbstractUnitRange{<:Integer},
    gene_index_per_position::AbstractVector{<:Integer},
    ::AbstractVector{<:Integer},
    ::Integer,
    own_block::Integer,
    metacell_index::Integer,
    row_index_per_entry::AbstractVector{<:Integer},
    value_per_entry::AbstractVector{<:Integer},
    entries::AbstractUnitRange{<:Integer},
    cell_total::Float64,
    metacell_denominator::Float64,
    is_punctuated::Bool,
    regularization::Float64,
    background::Float32,
)::Nothing
    cell_entry = first(entries)
    last_cell_entry = last(entries)
    n_items = 0
    @inbounds for position in positions
        gene_index = gene_index_per_position[position]
        while cell_entry <= last_cell_entry && row_index_per_entry[cell_entry] < gene_index
            cell_entry += 1
        end
        cell_UMIs = 0
        if cell_entry <= last_cell_entry && row_index_per_entry[cell_entry] == gene_index
            cell_UMIs = Int(value_per_entry[cell_entry])
        end
        metacell_UMIs = Int(UMIs_per_gene_per_metacell[gene_index, metacell_index])
        if cell_UMIs > 0 || metacell_UMIs > 0
            n_items += 1
            items.position_per_item[n_items] = position
            items.cell_value_per_item[n_items] = cell_UMIs
            items.metacell_value_per_item[n_items] = is_punctuated ? metacell_UMIs - cell_UMIs : metacell_UMIs
        end
    end
    compute_shifted_log_fractions!(items, n_items, cell_total, metacell_denominator, regularization, background)
    add_log_fraction_items!(sums, items, n_items, own_block)
    return nothing
end

# Room for the items of all the correlated genes of each band.
function log_fraction_items_per_band(
    positions_per_band::AbstractVector{<:AbstractUnitRange{<:Integer}},
)::Vector{LogFractionItems}
    return LogFractionItems[
        LogFractionItems(
            Vector{Int}(undef, length(positions) + 1),
            Vector{Float32}(undef, length(positions) + 1),
            Vector{Float32}(undef, length(positions) + 1),
            zeros(UInt32, length(positions) + 1),
        ) for positions in positions_per_band
    ]
end

# The log fraction of some `UMIs` out of `total_UMIs`, shifted by the `background` (the log fraction of zero UMIs), so
# that zero UMIs give exactly zero. The types are `Real` because `@turbo` calls this with SIMD vectors.
@inline function shifted_log_fraction(UMIs::Real, total_UMIs::Real, regularization::Real, background::Real)::Real
    return ifelse(UMIs > 0, regularized_log_fraction(UMIs, total_UMIs, regularization) - background, zero(background))
end

# Replace the UMIs of the first `n_items` by their shifted log fractions, out of the `cell_total` and the
# `metacell_total`.
function compute_shifted_log_fractions!(
    items::LogFractionItems,
    n_items::Integer,
    cell_total::Real,
    metacell_total::Real,
    regularization::Real,
    background::Real,
)::Nothing
    cell_value_per_item = items.cell_value_per_item
    metacell_value_per_item = items.metacell_value_per_item
    @checked_turbo for item in 1:n_items
        cell_value_per_item[item] =
            shifted_log_fraction(cell_value_per_item[item], cell_total, regularization, background)
        metacell_value_per_item[item] =
            shifted_log_fraction(metacell_value_per_item[item], metacell_total, regularization, background)
    end
    return nothing
end

# Add the shifted log fractions of the first `n_items` to all the sums of the `block`.
@inline function add_log_fraction_items!(
    sums::CorrelationSums,
    items::LogFractionItems,
    n_items::Integer,
    block::Integer,
)::Nothing
    @inbounds for item in 1:n_items
        position = items.position_per_item[item]
        cell_log_fraction = Float64(items.cell_value_per_item[item])
        metacell_log_fraction = Float64(items.metacell_value_per_item[item])
        sums.sum_cell[position, block] += cell_log_fraction
        sums.sum_cell_squared[position, block] += cell_log_fraction * cell_log_fraction
        sums.sum_metacell[position, block] += metacell_log_fraction
        sums.sum_metacell_squared[position, block] += metacell_log_fraction * metacell_log_fraction
        sums.sum_cell_metacell[position, block] += cell_log_fraction * metacell_log_fraction
    end
    return nothing
end

# Add the shifted log fractions of the first `n_items` to the sums of the `block` which involve the cell (`x`, `x^2`
# and `x y`).
@inline function add_cell_log_fraction_items!(
    sums::CorrelationSums,
    items::LogFractionItems,
    n_items::Integer,
    block::Integer,
)::Nothing
    @inbounds for item in 1:n_items
        position = items.position_per_item[item]
        cell_log_fraction = Float64(items.cell_value_per_item[item])
        sums.sum_cell[position, block] += cell_log_fraction
        sums.sum_cell_squared[position, block] += cell_log_fraction * cell_log_fraction
        sums.sum_cell_metacell[position, block] += cell_log_fraction * Float64(items.metacell_value_per_item[item])
    end
    return nothing
end

# Combine the sums of each target block's neighborhood own blocks for the correlated gene `positions` of a band, and set
# their correlations. A relative variance guard rejects the floating point residual of constant data. Target blocks with
# fewer than `min_block_cells` neighborhood cells are left as they are.
function combine_correlation_band!(
    correlation_per_gene_per_block::AbstractMatrix{Float32},
    combined_sums::CorrelationSums,
    sums::CorrelationSums,
    positions::AbstractUnitRange{<:Integer},
    gene_index_per_position::AbstractVector{<:Integer},
    own_blocks_per_target_block::AbstractVector{<:AbstractVector{<:Integer}},
    n_cells_per_target_block::AbstractVector{<:Integer},
    min_block_cells::Integer,
)::Nothing
    for target_block in eachindex(own_blocks_per_target_block)
        n_cells = n_cells_per_target_block[target_block]
        if n_cells < min_block_cells
            continue
        end
        combined_sum_cell = view(combined_sums.sum_cell, :, 1)
        combined_sum_cell_squared = view(combined_sums.sum_cell_squared, :, 1)
        combined_sum_metacell = view(combined_sums.sum_metacell, :, 1)
        combined_sum_metacell_squared = view(combined_sums.sum_metacell_squared, :, 1)
        combined_sum_cell_metacell = view(combined_sums.sum_cell_metacell, :, 1)
        fill!(combined_sum_cell, 0.0)
        fill!(combined_sum_cell_squared, 0.0)
        fill!(combined_sum_metacell, 0.0)
        fill!(combined_sum_metacell_squared, 0.0)
        fill!(combined_sum_cell_metacell, 0.0)
        for own_block in own_blocks_per_target_block[target_block]
            @inbounds for (band_position, position) in enumerate(positions)
                combined_sum_cell[band_position] += sums.sum_cell[position, own_block]
                combined_sum_cell_squared[band_position] += sums.sum_cell_squared[position, own_block]
                combined_sum_metacell[band_position] += sums.sum_metacell[position, own_block]
                combined_sum_metacell_squared[band_position] += sums.sum_metacell_squared[position, own_block]
                combined_sum_cell_metacell[band_position] += sums.sum_cell_metacell[position, own_block]
            end
        end
        @inbounds for (band_position, position) in enumerate(positions)
            sum_cell = combined_sum_cell[band_position]
            sum_cell_squared = combined_sum_cell_squared[band_position]
            sum_metacell = combined_sum_metacell[band_position]
            sum_metacell_squared = combined_sum_metacell_squared[band_position]
            cell_variance = n_cells * sum_cell_squared - sum_cell * sum_cell
            metacell_variance = n_cells * sum_metacell_squared - sum_metacell * sum_metacell
            if cell_variance > 1e-9 * n_cells * sum_cell_squared &&
               metacell_variance > 1e-9 * n_cells * sum_metacell_squared
                correlation_per_gene_per_block[gene_index_per_position[position], target_block] =
                    (n_cells * combined_sum_cell_metacell[band_position] - sum_cell * sum_metacell) /
                    sqrt(cell_variance * metacell_variance)
            end
        end
    end
    return nothing
end

# Correlate, per gene, each cell's log expression fraction against its reference's (metacell's) log expression fraction,
# over each target block's neighborhood, filling `correlation_per_gene_per_block` (rows indexed by the cell gene,
# prefilled with zeros). Like `own_block_punctuated_correlation_per_gene_per_block!`, this accumulates the Pearson
# sufficient statistics per gene and own block, then combines each target block's neighborhood own blocks.
#
# The reference isn't punctuated, so its log fraction of a gene is the same for all its cells. The log fractions are
# shifted by the log fraction of zero UMIs, so only the cells' stored entries contribute to the sums of `x`, `x^2` and
# `x y`.
# The gene X cell UMIs (as stored, lazy or not) are read once by `sweep_columns_in_bands` for these. The sums of `y` and
# `y^2` are the number of each own block's cells of each reference times its log fraction (or its square), added once
# per stored entry of the reference. The reference UMIs are per reference gene, whose index for each correlated gene is
# in `reference_gene_index_per_correlated_gene`. A cell participates iff it has an own block and a reference. Target
# blocks with fewer than `min_block_cells` neighborhood cells are left as zero.
function own_block_reference_correlation_per_gene_per_block!(
    correlation_per_gene_per_block::AbstractMatrix{Float32},
    own_block_index_per_cell::AbstractVector{<:Integer},
    is_in_neighborhood_per_own_block_per_target_block::Union{AbstractMatrix{Bool}, BitMatrix},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    reference_index_per_cell::AbstractVector{<:Integer},
    UMIs_per_reference_gene_per_reference::AbstractMatrix{<:Integer},
    total_UMIs_per_reference::AbstractVector{<:Integer},
    cell_gene_index_per_correlated_gene::AbstractVector{<:Integer},
    reference_gene_index_per_correlated_gene::AbstractVector{<:Integer},
    gene_fraction_regularization::AbstractFloat;
    min_block_cells::Integer = 2,
    name::AbstractString = "own_block_reference_correlation_per_gene_per_block",
)::Nothing
    n_genes, n_cells = size(UMIs_per_gene_per_cell)
    n_own_blocks = size(is_in_neighborhood_per_own_block_per_target_block, 1)
    n_references = length(total_UMIs_per_reference)
    @assert length(own_block_index_per_cell) == n_cells
    @assert length(reference_gene_index_per_correlated_gene) == length(cell_gene_index_per_correlated_gene)
    @assert size(UMIs_per_reference_gene_per_reference, 2) == n_references
    regularization = Float64(gene_fraction_regularization)

    order, gene_index_per_position, position_per_gene =
        correlated_gene_positions(cell_gene_index_per_correlated_gene, n_genes)
    n_positions = length(gene_index_per_position)
    reference_gene_index_per_position = Vector{Int}(reference_gene_index_per_correlated_gene[order])

    UMIs_per_gene_per_reference = reference_UMIs_in_cell_gene_order(
        plain_array(UMIs_per_reference_gene_per_reference),
        n_genes,
        gene_index_per_position,
        reference_gene_index_per_position,
    )
    weight_per_gene = correlated_gene_weights(UMIs_per_gene_per_reference, position_per_gene)
    rows_per_band = split_rows_into_bands(weight_per_gene, max_concurrent_workers())
    positions_per_band = positions_per_band_of(gene_index_per_position, rows_per_band)
    reference_entries = metacell_entries_per_band(UMIs_per_gene_per_reference, rows_per_band)

    participating_cell_indices, n_cells_per_own_block =
        participating_cells(own_block_index_per_cell, reference_index_per_cell, n_own_blocks)
    n_cells_per_own_block_per_reference = sparse(
        own_block_index_per_cell[participating_cell_indices],
        reference_index_per_cell[participating_cell_indices],
        ones(Int, length(participating_cell_indices)),
        n_own_blocks,
        n_references,
    )

    sums = CorrelationSums(n_positions, n_own_blocks)
    items_per_band = log_fraction_items_per_band(positions_per_band)
    background = regularized_log_fraction(0, 1, regularization)
    # The bands read the cells' total UMIs in cell order, so a memory-mapped vector is first read by all workers.
    touch_mapped_pages(total_UMIs_per_cell)
    sweep_columns_in_bands(
        UMIs_per_gene_per_cell;
        rows_per_band,
        columns = participating_cell_indices,
        name,
    ) do band_index, cell_index, row_index_per_entry, value_per_entry, entries
        reference_index = reference_index_per_cell[cell_index]
        accumulate_reference_cell!(
            sums,
            items_per_band[band_index],
            reference_entries,
            reference_gene_index_per_position,
            position_per_gene,
            band_index,
            own_block_index_per_cell[cell_index],
            reference_index,
            row_index_per_entry,
            value_per_entry,
            entries,
            Float64(total_UMIs_per_cell[cell_index]),
            Float64(total_UMIs_per_reference[reference_index]),
            regularization,
            background,
        )
        return nothing
    end

    combine_correlation_sums!(
        correlation_per_gene_per_block,
        sums,
        positions_per_band,
        gene_index_per_position,
        is_in_neighborhood_per_own_block_per_target_block,
        n_cells_per_own_block,
        min_block_cells,
        name,
    ) do band_index
        add_reference_log_fractions!(
            sums,
            reference_entries,
            reference_gene_index_per_position,
            positions_per_band[band_index],
            position_per_gene,
            band_index,
            n_cells_per_own_block_per_reference,
            total_UMIs_per_reference,
            regularization,
            background,
        )
        return nothing
    end
    return nothing
end

# The UMIs of the references with their rows in the order of the cell genes. Sparse UMIs whose genes are the cell genes
# are used as they are. Otherwise this is a copy of the rows of the correlated genes. Dense UMIs are used as they are,
# and read through the reference gene index of each position.
function reference_UMIs_in_cell_gene_order(
    UMIs_per_reference_gene_per_reference::SparseMatrixCSC,
    n_genes::Integer,
    gene_index_per_position::AbstractVector{<:Integer},
    reference_gene_index_per_position::AbstractVector{<:Integer},
)::SparseMatrixCSC
    n_reference_genes, n_references = size(UMIs_per_reference_gene_per_reference)
    if n_reference_genes == n_genes && gene_index_per_position == reference_gene_index_per_position
        return UMIs_per_reference_gene_per_reference
    end
    gene_index_per_reference_gene = zeros(Int, n_reference_genes)
    gene_index_per_reference_gene[reference_gene_index_per_position] .= gene_index_per_position
    gene_index_per_kept_entry = Int[]
    reference_index_per_kept_entry = Int[]
    UMIs_per_kept_entry = eltype(UMIs_per_reference_gene_per_reference)[]
    reference_gene_index_per_entry = rowvals(UMIs_per_reference_gene_per_reference)
    UMIs_per_entry = nonzeros(UMIs_per_reference_gene_per_reference)
    for reference_index in 1:n_references
        for entry in nzrange(UMIs_per_reference_gene_per_reference, reference_index)
            gene_index = gene_index_per_reference_gene[reference_gene_index_per_entry[entry]]
            if gene_index > 0
                push!(gene_index_per_kept_entry, gene_index)
                push!(reference_index_per_kept_entry, reference_index)
                push!(UMIs_per_kept_entry, UMIs_per_entry[entry])
            end
        end
    end
    return sparse(gene_index_per_kept_entry, reference_index_per_kept_entry, UMIs_per_kept_entry, n_genes, n_references)
end

function reference_UMIs_in_cell_gene_order(
    UMIs_per_reference_gene_per_reference::AbstractMatrix,
    ::Integer,
    ::AbstractVector{<:Integer},
    ::AbstractVector{<:Integer},
)::AbstractMatrix
    return UMIs_per_reference_gene_per_reference
end

# Add the log fractions of each correlated gene of the band with UMIs in a cell, and of its reference, to the sums of
# the cell's own block which involve the cell (`x`, `x^2` and `x y`). The cell's entries of the band are `entries` of
# `row_index_per_entry` and `value_per_entry`. The band's `items` hold the genes until their log fractions are added.
function accumulate_reference_cell!(
    sums::CorrelationSums,
    items::LogFractionItems,
    reference_entries::NamedTuple,
    ::AbstractVector{<:Integer},
    position_per_gene::AbstractVector{<:Integer},
    band_index::Integer,
    own_block::Integer,
    reference_index::Integer,
    row_index_per_entry::AbstractVector{<:Integer},
    value_per_entry::AbstractVector{<:Integer},
    entries::AbstractUnitRange{<:Integer},
    cell_total::Float64,
    reference_total::Float64,
    regularization::Float64,
    background::Float32,
)::Nothing
    reference_gene_index_per_entry = reference_entries.gene_index_per_entry
    reference_UMIs_per_entry = reference_entries.UMIs_per_entry
    reference_entry = reference_entries.first_entry_per_band_per_metacell[band_index, reference_index]
    last_reference_entry = reference_entries.first_entry_per_band_per_metacell[band_index + 1, reference_index] - 1
    n_items = 0
    @inbounds for cell_entry in entries
        gene_index = row_index_per_entry[cell_entry]
        position = position_per_gene[gene_index]
        if position > 0
            while reference_entry <= last_reference_entry &&
                  reference_gene_index_per_entry[reference_entry] < gene_index
                reference_entry += 1
            end
            reference_UMIs = 0
            if reference_entry <= last_reference_entry && reference_gene_index_per_entry[reference_entry] == gene_index
                reference_UMIs = Int(reference_UMIs_per_entry[reference_entry])
            end
            n_items += 1
            items.position_per_item[n_items] = position
            items.cell_value_per_item[n_items] = value_per_entry[cell_entry]
            items.metacell_value_per_item[n_items] = reference_UMIs
        end
    end
    compute_shifted_log_fractions!(items, n_items, cell_total, reference_total, regularization, background)
    add_cell_log_fraction_items!(sums, items, n_items, own_block)
    return nothing
end

function accumulate_reference_cell!(
    sums::CorrelationSums,
    items::LogFractionItems,
    UMIs_per_reference_gene_per_reference::AbstractMatrix,
    reference_gene_index_per_position::AbstractVector{<:Integer},
    position_per_gene::AbstractVector{<:Integer},
    ::Integer,
    own_block::Integer,
    reference_index::Integer,
    row_index_per_entry::AbstractVector{<:Integer},
    value_per_entry::AbstractVector{<:Integer},
    entries::AbstractUnitRange{<:Integer},
    cell_total::Float64,
    reference_total::Float64,
    regularization::Float64,
    background::Float32,
)::Nothing
    n_items = 0
    @inbounds for cell_entry in entries
        position = position_per_gene[row_index_per_entry[cell_entry]]
        if position > 0
            reference_gene_index = reference_gene_index_per_position[position]
            n_items += 1
            items.position_per_item[n_items] = position
            items.cell_value_per_item[n_items] = value_per_entry[cell_entry]
            items.metacell_value_per_item[n_items] =
                UMIs_per_reference_gene_per_reference[reference_gene_index, reference_index]
        end
    end
    compute_shifted_log_fractions!(items, n_items, cell_total, reference_total, regularization, background)
    add_cell_log_fraction_items!(sums, items, n_items, own_block)
    return nothing
end

# Add the log fractions of the references to the sums of `y` and `y^2` of the correlated genes of a band, for each own
# block, times the number of the block's cells of each reference. Genes with no UMIs in a reference add nothing.
function add_reference_log_fractions!(
    sums::CorrelationSums,
    reference_entries::NamedTuple,
    ::AbstractVector{<:Integer},
    ::AbstractUnitRange{<:Integer},
    position_per_gene::AbstractVector{<:Integer},
    band_index::Integer,
    n_cells_per_own_block_per_reference::SparseMatrixCSC{<:Integer},
    total_UMIs_per_reference::AbstractVector{<:Integer},
    regularization::Float64,
    background::Float32,
)::Nothing
    reference_gene_index_per_entry = reference_entries.gene_index_per_entry
    reference_UMIs_per_entry = reference_entries.UMIs_per_entry
    own_block_per_count = rowvals(n_cells_per_own_block_per_reference)
    n_cells_per_count = nonzeros(n_cells_per_own_block_per_reference)
    for reference_index in axes(n_cells_per_own_block_per_reference, 2)
        counts = nzrange(n_cells_per_own_block_per_reference, reference_index)
        if isempty(counts)
            continue
        end
        reference_total = Float64(total_UMIs_per_reference[reference_index])
        first_entry = reference_entries.first_entry_per_band_per_metacell[band_index, reference_index]
        last_entry = reference_entries.first_entry_per_band_per_metacell[band_index + 1, reference_index] - 1
        @inbounds for entry in first_entry:last_entry
            position = position_per_gene[reference_gene_index_per_entry[entry]]
            if position > 0
                reference_log_fraction = Float64(
                    shifted_log_fraction(reference_UMIs_per_entry[entry], reference_total, regularization, background),
                )
                add_reference_log_fraction_per_block!(
                    sums,
                    position,
                    reference_log_fraction,
                    own_block_per_count,
                    n_cells_per_count,
                    counts,
                )
            end
        end
    end
    return nothing
end

function add_reference_log_fractions!(
    sums::CorrelationSums,
    UMIs_per_reference_gene_per_reference::AbstractMatrix,
    reference_gene_index_per_position::AbstractVector{<:Integer},
    positions::AbstractUnitRange{<:Integer},
    ::AbstractVector{<:Integer},
    ::Integer,
    n_cells_per_own_block_per_reference::SparseMatrixCSC{<:Integer},
    total_UMIs_per_reference::AbstractVector{<:Integer},
    regularization::Float64,
    background::Float32,
)::Nothing
    own_block_per_count = rowvals(n_cells_per_own_block_per_reference)
    n_cells_per_count = nonzeros(n_cells_per_own_block_per_reference)
    for reference_index in axes(n_cells_per_own_block_per_reference, 2)
        counts = nzrange(n_cells_per_own_block_per_reference, reference_index)
        if isempty(counts)
            continue
        end
        reference_total = Float64(total_UMIs_per_reference[reference_index])
        @inbounds for position in positions
            reference_gene_index = reference_gene_index_per_position[position]
            reference_UMIs = UMIs_per_reference_gene_per_reference[reference_gene_index, reference_index]
            if reference_UMIs > 0
                reference_log_fraction =
                    Float64(shifted_log_fraction(reference_UMIs, reference_total, regularization, background))
                add_reference_log_fraction_per_block!(
                    sums,
                    position,
                    reference_log_fraction,
                    own_block_per_count,
                    n_cells_per_count,
                    counts,
                )
            end
        end
    end
    return nothing
end

# Add a reference's log fraction of the gene at `position`, and its square, to the sums of each own block, times the
# number of the block's cells of the reference.
@inline function add_reference_log_fraction_per_block!(
    sums::CorrelationSums,
    position::Integer,
    reference_log_fraction::Float64,
    own_block_per_count::AbstractVector{<:Integer},
    n_cells_per_count::AbstractVector{<:Integer},
    counts::AbstractUnitRange{<:Integer},
)::Nothing
    @inbounds for count_index in counts
        own_block = own_block_per_count[count_index]
        n_cells = n_cells_per_count[count_index]
        sums.sum_metacell[position, own_block] += n_cells * reference_log_fraction
        sums.sum_metacell_squared[position, own_block] += n_cells * reference_log_fraction * reference_log_fraction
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

# Set `UMIs_per_position` to the sums of the UMIs of a cell's sparse `column` per position of its genes in
# `position_per_gene`. A gene whose position is zero isn't summed.
@inline function sum_cell_UMIs_per_position!(
    UMIs_per_position::AbstractVector{<:Unsigned},
    column::SparseArrays.SparseVectorUnion{<:Integer},
    position_per_gene::AbstractVector{<:Integer},
)::Nothing
    fill!(UMIs_per_position, 0)
    add_cell_UMIs_per_position!(
        UMIs_per_position,
        SparseArrays.nonzeroinds(column),
        nonzeros(column),
        position_per_gene,
    )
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
    stored_indices = nzrange(UMIs_per_gene_per_cell, cell_index)
    add_cell_UMIs_per_position!(
        UMIs_per_position,
        view(rowvals(UMIs_per_gene_per_cell), stored_indices),
        view(nonzeros(UMIs_per_gene_per_cell), stored_indices),
        position_per_gene,
    )
    return nothing
end

# Add to `UMIs_per_position` the `UMIs_per_stored` of a cell's genes `gene_index_per_stored` per position of the genes
# in `position_per_gene`. A gene whose position is zero isn't added.
@inline function add_cell_UMIs_per_position!(
    UMIs_per_position::AbstractVector{<:Unsigned},
    gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer},
    position_per_gene::AbstractVector{<:Integer},
)::Nothing
    @inbounds for stored_index in eachindex(gene_index_per_stored, UMIs_per_stored)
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

# The share of the available memory the data filled by a sweep over the cells may take.
const SWEEP_MEMORY_SHARE = 4

# The most bytes the data filled by a sweep over the cells may take, if not computed from the available memory. This is
# used by the tests.
const SWEEP_BYTES_OVERRIDE = Ref{Maybe{Int}}(nothing)

# The most bytes the data filled by a sweep over the cells may take.
function max_sweep_bytes()::Int
    bytes_override = SWEEP_BYTES_OVERRIDE[]
    if bytes_override === nothing
        return fld(available_memory_bytes(), SWEEP_MEMORY_SHARE)
    else
        return bytes_override
    end
end

# The items in consecutive batches, whose `bytes_per_item` sum to at most `max_batch_bytes` in each batch. An item that
# takes more is a batch of its own.
function items_per_batch_by_bytes(
    bytes_per_item::AbstractVector{<:Integer};
    max_batch_bytes::Integer = max_sweep_bytes(),
)::Vector{UnitRange{Int}}
    n_items = length(bytes_per_item)
    items_per_batch = UnitRange{Int}[]
    first_batch_item = 1
    while first_batch_item <= n_items
        last_batch_item = first_batch_item
        batch_bytes = bytes_per_item[first_batch_item]
        while last_batch_item < n_items && batch_bytes + bytes_per_item[last_batch_item + 1] <= max_batch_bytes
            last_batch_item += 1
            batch_bytes += bytes_per_item[last_batch_item]
        end
        push!(items_per_batch, first_batch_item:last_batch_item)
        first_batch_item = last_batch_item + 1
    end
    return items_per_batch
end

# The indices of the entries of an axis of `n_entries` for which `is_selected(index)`, in order. These are indices of an
# axis, so they are `UInt32`.
function indices_where(is_selected::F, n_entries::Integer)::Vector{UInt32} where {F <: Function}
    @assert n_entries <= typemax(UInt32)
    indices = Vector{UInt32}(undef, count(is_selected, 1:n_entries))
    position = 0
    for index in 1:n_entries
        if is_selected(index)
            position += 1
            indices[position] = index
        end
    end
    @assert position == length(indices)
    return indices
end

# The indices of the entries of the `values` that are above zero, in order, as [`indices_where`](@ref) gives them.
function indices_of_positive_entries(values::AbstractVector{<:Integer})::Vector{UInt32}
    return indices_where(index -> values[index] > 0, length(values))
end

# The cells of a batch of blocks, in storage order, and the position of each one's block among the batch blocks. The
# `block_cell_indices_per_batch_block` must not share cells. Sets each batch cell's position in the
# `batch_cell_position_per_cell`, which must be zero for every cell before, and should be zeroed again for the batch
# cells after.
function batch_cells_of_blocks!(
    batch_cell_position_per_cell::AbstractVector{UInt32},
    block_cell_indices_per_batch_block::AbstractVector{<:AbstractVector{<:Integer}},
)::Tuple{Vector{UInt32}, Vector{UInt32}}
    for block_cell_indices in block_cell_indices_per_batch_block
        batch_cell_position_per_cell[block_cell_indices] .= 1
    end
    indices_of_batch_cells = indices_of_positive_entries(batch_cell_position_per_cell)
    n_batch_cells = length(indices_of_batch_cells)
    @assert n_batch_cells == sum(length, block_cell_indices_per_batch_block; init = 0)
    batch_cell_position_per_cell[indices_of_batch_cells] .= 1:n_batch_cells
    batch_block_position_per_batch_cell = Vector{UInt32}(undef, n_batch_cells)
    for (batch_block_position, block_cell_indices) in enumerate(block_cell_indices_per_batch_block)
        for cell_index in block_cell_indices
            batch_block_position_per_batch_cell[batch_cell_position_per_cell[cell_index]] = batch_block_position
        end
    end
    return indices_of_batch_cells, batch_block_position_per_batch_cell
end

# The columns a chunk of a `ColumnEntriesPool` holds at least.
const COLUMNS_PER_CHUNK = 64

# The next entry a worker of a sweep into a `ColumnEntriesPool` writes, and the last entry of its chunk. Only its worker
# writes them. The padding puts each worker's entries on their own cache lines, so the workers don't contend for them.
mutable struct WorkerChunk
    next_entry::Int
    last_entry::Int
    padding::NTuple{6, Int}
end

function WorkerChunk()::WorkerChunk
    return WorkerChunk(1, 0, ntuple(_ -> 0, 6))
end

# The entries a sweep keeps of some rows of each of some columns of a sparse matrix, in chunks of one pool. The entries
# of a column follow each other, and the row position of an entry is its row's position in the rows its column keeps,
# of type `P`. A worker of the sweep appends the columns it reads to its chunk, and claims the next chunk when less than
# the largest column's entries remain in it. The pool's entries are allocated `undef`, or given by the caller (for
# example, the vectors of matrices of a temporary daf), so only the chunks a sweep fills become resident.
struct ColumnEntriesPool{T <: Integer, P <: Unsigned}
    row_position_per_entry::Vector{P}
    value_per_entry::Vector{T}
    first_entry_per_column_position::Vector{Int}
    n_entries_per_column_position::Vector{UInt32}
    chunk_per_worker::Vector{WorkerChunk}
    max_column_entries::Int
    chunk_entries::Int
    n_chunks::Int
end

# The entries of each chunk of a pool for sweeps by at most `n_workers` workers, whose stored entries are at most
# `n_stored_entries` in all and at most `max_column_entries` in each column, and its number of chunks.
function column_entries_pool_chunks(;
    n_stored_entries::Integer,
    max_column_entries::Integer,
    n_workers::Integer,
)::Tuple{Int, Int}
    max_column_entries = max(Int(max_column_entries), 1)
    chunk_entries = COLUMNS_PER_CHUNK * max_column_entries
    # A worker leaves a chunk only when less than `max_column_entries` remain in it, so each chunk it leaves holds more
    # than `chunk_entries - max_column_entries` entries. Each worker has one more chunk, partly filled.
    n_chunks = cld(Int(n_stored_entries), chunk_entries - max_column_entries + 1) + Int(n_workers)
    return (chunk_entries, n_chunks)
end

# A pool for sweeps of at most `n_columns` columns, by at most `n_workers` workers, whose stored entries are at most
# `n_stored_entries` in all and at most `max_column_entries` in each column. The row positions are of type `P`. The
# `row_position_per_entry` and `value_per_entry` are given by the caller, or allocated `undef`; given, they hold at
# least the entries of the `column_entries_pool_chunks`.
function ColumnEntriesPool{T}(;
    n_columns::Integer,
    n_stored_entries::Integer,
    max_column_entries::Integer,
    n_workers::Integer,
    row_position_type::Type{P} = UInt32,  # NOLINT
    row_position_per_entry::Maybe{Vector{P}} = nothing,
    value_per_entry::Maybe{Vector{T}} = nothing,
)::ColumnEntriesPool{T, P} where {T <: Integer, P <: Unsigned}
    chunk_entries, n_chunks = column_entries_pool_chunks(; n_stored_entries, max_column_entries, n_workers)
    max_column_entries = max(Int(max_column_entries), 1)
    n_entries = n_chunks * chunk_entries
    if row_position_per_entry === nothing
        row_position_per_entry = Vector{P}(undef, n_entries)
    end
    if value_per_entry === nothing
        value_per_entry = Vector{T}(undef, n_entries)
    end
    @assert length(row_position_per_entry) >= n_entries
    @assert length(value_per_entry) >= n_entries
    return ColumnEntriesPool{T, P}(
        row_position_per_entry,
        value_per_entry,
        Vector{Int}(undef, n_columns),
        Vector{UInt32}(undef, n_columns),
        WorkerChunk[WorkerChunk() for _ in 1:n_workers],
        max_column_entries,
        chunk_entries,
        n_chunks,
    )
end

# Sweep the `columns` of the sparse `matrix` into the `pool`, in one parallel pass in storage order. The column at each
# `position` of the `columns` keeps its entries of the sorted rows of its row set,
# `rows_per_row_set[row_set_per_column_position[position]]`. After keeping them, `after_column(position, column_index,
# entries)` is called with the range of these entries in the pool.
function sweep_column_entries_into_pool!(
    after_column::F,
    pool::ColumnEntriesPool,
    matrix::AbstractMatrix{<:Integer};
    columns::AbstractVector{<:Integer},
    row_set_per_column_position::AbstractVector{<:Integer},
    rows_per_row_set::AbstractVector{<:AbstractVector{<:Integer}},
    name::AbstractString,
)::Nothing where {F <: Function}
    @assert matrix isa AbstractSparseMatrixCSC
    n_columns = length(columns)
    @assert length(row_set_per_column_position) == n_columns
    @assert n_columns <= length(pool.first_entry_per_column_position)
    @assert max_worker_id(n_columns) <= length(pool.chunk_per_worker)
    for worker_chunk in pool.chunk_per_worker
        worker_chunk.next_entry = 1
        worker_chunk.last_entry = 0
    end
    next_chunk_index = Atomic{Int}(1)
    parallel_foreach_column_wo_rng(
        matrix;
        columns,
        name,
        progress = DebugProgress(n_columns; group = :mcs_loops, desc = name),
        progress_chunk = 100,
    ) do column_position, column_index, column
        worker_chunk = pool.chunk_per_worker[current_worker_id(column_position, n_columns)]
        next_entry = worker_chunk.next_entry
        if worker_chunk.last_entry - next_entry + 1 < pool.max_column_entries
            chunk_index = atomic_add!(next_chunk_index, 1)
            @assert chunk_index <= pool.n_chunks
            next_entry = (chunk_index - 1) * pool.chunk_entries + 1
            worker_chunk.last_entry = chunk_index * pool.chunk_entries
        end
        first_entry = next_entry
        for (row_position, value) in
            stored_values_at_rows(column, rows_per_row_set[row_set_per_column_position[column_position]])
            pool.row_position_per_entry[next_entry] = row_position
            pool.value_per_entry[next_entry] = value
            next_entry += 1
        end
        @assert next_entry - first_entry <= pool.max_column_entries
        pool.first_entry_per_column_position[column_position] = first_entry
        pool.n_entries_per_column_position[column_position] = next_entry - first_entry
        worker_chunk.next_entry = next_entry
        after_column(column_position, column_index, first_entry:(next_entry - 1))
        return nothing
    end
    return nothing
end

end  # module
