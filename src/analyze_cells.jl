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

# The number of stored entries in a window of `sweep_cells_in_bands`, unless a single cell has more.
const BAND_SWEEP_WINDOW_ENTRIES = 32 * 1024

# Split the rows into `n_bands` contiguous ranges, which cover all of them in order, with about equal sums of their
# `weight_per_row`. A band may be empty, e.g. when there are more bands than rows.
function split_rows_into_bands(weight_per_row::AbstractVector{<:Real}, n_bands::Integer)::Vector{UnitRange{Int}}
    @assert n_bands > 0
    n_rows = length(weight_per_row)
    total_weight = sum(weight_per_row; init = 0.0)
    rows_per_band = Vector{UnitRange{Int}}(undef, n_bands)
    first_row = 1
    cumulative_weight = 0.0
    for band_index in 1:n_bands
        last_row = first_row - 1
        if band_index == n_bands
            last_row = n_rows
        else
            target_weight = total_weight * band_index / n_bands
            while last_row < n_rows && cumulative_weight + weight_per_row[last_row + 1] <= target_weight
                last_row += 1
                cumulative_weight += weight_per_row[last_row]
            end
        end
        rows_per_band[band_index] = first_row:last_row
        first_row = last_row + 1
    end
    return rows_per_band
end

# The stored entries of the windows of `sweep_cells_in_bands`, when all of them are in memory.
struct InMemorySweepEntries{R <: AbstractVector{<:Integer}, V <: AbstractVector}
    row_index_per_entry::R
    value_per_entry::V
end

# The stored entries of the windows of `sweep_cells_in_bands` of a lazy matrix, decoded into a buffer per window slot.
struct DecodedSweepEntries{M <: AbstractMatrix, S, I <: Integer, V}
    matrix::M
    alignment::Int
    scratch_per_band::Vector{S}
    row_index_per_entry_per_slot::Vector{Vector{I}}
    value_per_entry_per_slot::Vector{Vector{V}}
end

# The row indices and values of the window whose stored entries start at `first_entry`, held in the window slot `slot`,
# and the offset of the window's entries in them.
function window_arrays(entries::InMemorySweepEntries, ::Integer, ::Integer)::Tuple
    return (entries.row_index_per_entry, entries.value_per_entry, 0)
end

function window_arrays(entries::DecodedSweepEntries, slot::Integer, first_entry::Integer)::Tuple
    return (entries.row_index_per_entry_per_slot[slot], entries.value_per_entry_per_slot[slot], first_entry - 1)
end

# Decode the share of the band `band_index` of the stored entries `first_entry:last_entry` of the window `window_index`
# into its window slot `slot`. The entries are cut at multiples of the alignment, and the pieces are dealt to the bands
# in turn, starting at a different band in each window.
#
# Entries in memory need no decoding. Instead, the band touches each memory page of its share of the entries, a
# contiguous range of them. So a memory mapped matrix is read from its file in storage order, by all the bands, ahead
# of the visits, rather than by the first band to visit each window.
function decode_window_share!(
    entries::InMemorySweepEntries,
    band_index::Integer,
    n_bands::Integer,
    ::Integer,
    ::Integer,
    first_entry::Integer,
    last_entry::Integer,
)::Nothing
    n_entries = last_entry - first_entry + 1
    share_first_entry = first_entry + div(n_entries * (band_index - 1), n_bands)
    share_last_entry = first_entry + div(n_entries * band_index, n_bands) - 1
    share_entries = share_first_entry:share_last_entry
    touch_mapped_pages(entries.row_index_per_entry, share_entries)
    touch_mapped_pages(entries.value_per_entry, share_entries)
    return nothing
end

function decode_window_share!(
    entries::DecodedSweepEntries,
    band_index::Integer,
    n_bands::Integer,
    window_index::Integer,
    slot::Integer,
    first_entry::Integer,
    last_entry::Integer,
)::Nothing
    row_index_per_entry = entries.row_index_per_entry_per_slot[slot]
    value_per_entry = entries.value_per_entry_per_slot[slot]
    scratch = entries.scratch_per_band[band_index]
    alignment = entries.alignment
    offset = first_entry - 1
    piece_index = 0
    piece_first_entry = first_entry
    while piece_first_entry <= last_entry
        piece_last_entry = min(last_entry, (div(piece_first_entry - 1, alignment) + 1) * alignment)
        piece_index += 1
        if mod(piece_index + window_index, n_bands) == band_index - 1
            buffer_range = (piece_first_entry - offset):(piece_last_entry - offset)
            read_stored_entries!(
                view(row_index_per_entry, buffer_range),
                view(value_per_entry, buffer_range),
                scratch,
                entries.matrix,
                piece_first_entry:piece_last_entry,
            )
        end
        piece_first_entry = piece_last_entry + 1
    end
    return nothing
end

# Call `visit(band_index, cell_index, row_index_per_entry, value_per_entry, entries)` for each of the `rows_per_band`
# (from `split_rows_into_bands`) and each of the `cell_indices`, in the order of the cells. The cells are ascending
# columns of the sparse `UMIs_per_gene_per_cell`, as stored, lazy or not. The `entries` are the positions in
# `row_index_per_entry` and `value_per_entry` of the cell's stored entries in the band's rows. These arrays are valid
# only during the call.
#
# The bands run at the same time, one task each, so there are at most `max_concurrent_workers()` of them. The cells are
# cut into windows of whole cells, each with about `window_entries` stored entries. Each window passes from the first
# band to the last through `HandoffRing`s, so the bands work on different windows at the same time. A window carries
# each band's start in each of its cells, which the band before it sets. The stored entries of a lazy matrix are decoded
# `n_bands` windows ahead, each band decoding its share of each window. The memory pages of entries in memory are
# touched the same way, so a memory mapped matrix is read in storage order. Nothing is allocated per window.
function sweep_cells_in_bands(
    visit::Function,
    UMIs_per_gene_per_cell::AbstractMatrix,
    cell_indices::AbstractVector{<:Integer},
    rows_per_band::AbstractVector{<:AbstractUnitRange{<:Integer}};
    name::AbstractString = "sweep_cells_in_bands",
    window_entries::Integer = BAND_SWEEP_WINDOW_ENTRIES,
)::Nothing
    n_rows = size(UMIs_per_gene_per_cell, 1)
    n_bands = length(rows_per_band)
    @assert 1 <= n_bands <= max_concurrent_workers()
    @assert first(rows_per_band[1]) == 1 && last(rows_per_band[end]) == n_rows
    @assert all(band_index -> first(rows_per_band[band_index]) == last(rows_per_band[band_index - 1]) + 1, 2:n_bands)
    @assert all(position -> cell_indices[position - 1] < cell_indices[position], 2:length(cell_indices))
    if isempty(cell_indices)
        return nothing
    end

    scratch_per_band = Any[stored_entries_scratch(UMIs_per_gene_per_cell) for _ in 1:n_bands]
    is_in_memory = any(isnothing, scratch_per_band)
    plain_UMIs_per_gene_per_cell = is_in_memory ? plain_array(UMIs_per_gene_per_cell) : nothing
    @assert !is_in_memory || plain_UMIs_per_gene_per_cell isa SparseMatrixCSC
    colptr = SparseArrays.getcolptr(is_in_memory ? plain_UMIs_per_gene_per_cell : UMIs_per_gene_per_cell)
    first_position_per_window, max_window_entries, max_window_cells =
        windows_of_cells(colptr, cell_indices, window_entries)

    n_slots = 2 * n_bands
    sweep_entries = if is_in_memory
        InMemorySweepEntries(rowvals(plain_UMIs_per_gene_per_cell), nonzeros(plain_UMIs_per_gene_per_cell))
    else
        DecodedSweepEntries(
            UMIs_per_gene_per_cell,
            stored_entries_alignment(UMIs_per_gene_per_cell),
            identity.(scratch_per_band),
            buffer_per_slot(SparseArrays.indtype(UMIs_per_gene_per_cell), n_slots, max_window_entries),
            buffer_per_slot(eltype(UMIs_per_gene_per_cell), n_slots, max_window_entries),
        )
    end
    start_per_window_cell_per_slot = buffer_per_slot(Int, n_slots, max_window_cells)
    ring_capacity::Int = n_bands + 1
    ring_per_band = HandoffRing{Int}[HandoffRing{Int}(ring_capacity) for _ in 1:n_bands]

    # The first band to fail fails every ring, which releases the other bands from their waits. Only its exception is
    # rethrown.
    did_fail = Threads.Atomic{Bool}(false)
    parallel_loop_wo_rng(1:n_bands; name) do band_index
        try
            sweep_band!(
                visit,
                band_index,
                rows_per_band[band_index],
                n_bands,
                colptr,
                cell_indices,
                first_position_per_window,
                sweep_entries,
                start_per_window_cell_per_slot,
                ring_per_band,
            )
        catch
            if !Threads.atomic_xchg!(did_fail, true)
                for ring in ring_per_band
                    fail!(ring)
                end
                rethrow()
            end
        end
        return nothing
    end

    return nothing
end

# Cut the `cell_indices` into the windows of `sweep_cells_in_bands`: runs of whole cells, each with at most
# `window_entries` stored entries (in `colptr`) unless a single cell has more. Return the first position (in the
# `cell_indices`) of each window followed by one past the last, the most entries of a window, and the most cells of one.
function windows_of_cells(
    colptr::AbstractVector{<:Integer},
    cell_indices::AbstractVector{<:Integer},
    window_entries::Integer,
)::Tuple{Vector{Int}, Int, Int}
    n_positions = length(cell_indices)
    first_position_per_window = Int[]
    max_window_entries = 0
    max_window_cells = 0
    position = 1
    while position <= n_positions
        push!(first_position_per_window, position)
        first_window_position = position
        first_entry = Int(colptr[cell_indices[position]])
        position += 1
        while position <= n_positions && Int(colptr[cell_indices[position] + 1]) - first_entry <= window_entries
            position += 1
        end
        max_window_entries = max(max_window_entries, Int(colptr[cell_indices[position - 1] + 1]) - first_entry)
        max_window_cells = max(max_window_cells, position - first_window_position)
    end
    push!(first_position_per_window, n_positions + 1)
    return (first_position_per_window, max_window_entries, max_window_cells)
end

# A buffer of `n_elements` elements of type `T` for each of the `n_slots` window slots of `sweep_cells_in_bands`.
function buffer_per_slot(::Type{T}, n_slots::Integer, n_elements::Integer)::Vector{Vector{T}} where {T}
    return Vector{T}[Vector{T}(undef, n_elements) for _ in 1:n_slots]
end

# The work of one band of `sweep_cells_in_bands`. Token `t` decodes the band's share of window `t + n_bands`, then
# visits window `t`. The first band starts token `t` only after the last band is done with token `t - n_bands`. So the
# window it visits is fully decoded, and no band uses the slot of the window it decodes (the window index modulo
# `2 * n_bands`).
function sweep_band!(
    visit::Function,
    band_index::Integer,
    rows::AbstractUnitRange{<:Integer},
    n_bands::Integer,
    colptr::AbstractVector{<:Integer},
    cell_indices::AbstractVector{<:Integer},
    first_position_per_window::AbstractVector{<:Integer},
    sweep_entries::Union{InMemorySweepEntries, DecodedSweepEntries},
    start_per_window_cell_per_slot::AbstractVector{<:AbstractVector{<:Integer}},
    ring_per_band::AbstractVector{<:HandoffRing{Int}},
)::Nothing
    n_windows = length(first_position_per_window) - 1
    n_slots = 2 * n_bands
    input_ring = ring_per_band[band_index == 1 ? n_bands : band_index - 1]
    output_ring = ring_per_band[band_index]
    last_row = last(rows)
    is_last_band = band_index == n_bands

    for token in (1 - n_bands):n_windows
        if band_index > 1
            @assert take!(input_ring) == token
        elseif token >= 1
            @assert take!(input_ring) == token - n_bands
        end

        decoded_window = token + n_bands
        if decoded_window <= n_windows
            decode_window_share!(
                sweep_entries,
                band_index,
                n_bands,
                decoded_window,
                mod1(decoded_window, n_slots),
                Int(colptr[cell_indices[first_position_per_window[decoded_window]]]),
                Int(colptr[cell_indices[first_position_per_window[decoded_window + 1] - 1] + 1]) - 1,
            )
        end

        if token >= 1
            slot = mod1(token, n_slots)
            first_position = first_position_per_window[token]
            row_index_per_entry, value_per_entry, offset =
                window_arrays(sweep_entries, slot, Int(colptr[cell_indices[first_position]]))
            start_per_window_cell = start_per_window_cell_per_slot[slot]
            for position in first_position:(first_position_per_window[token + 1] - 1)
                window_cell = position - first_position + 1
                cell_index = cell_indices[position]
                first_entry = band_index == 1 ? Int(colptr[cell_index]) - offset : start_per_window_cell[window_cell]
                last_cell_entry = Int(colptr[cell_index + 1]) - 1 - offset
                if is_last_band
                    end_entry = last_cell_entry + 1
                else
                    end_entry = first_entry
                    @inbounds while end_entry <= last_cell_entry && row_index_per_entry[end_entry] <= last_row
                        end_entry += 1
                    end
                    start_per_window_cell[window_cell] = end_entry
                end
                visit(band_index, cell_index, row_index_per_entry, value_per_entry, first_entry:(end_entry - 1))
            end
        end

        put!(output_ring, token)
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
# The gene X cell UMIs (as stored, lazy or not) are read once by `sweep_cells_in_bands`, and the gene X metacell UMIs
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
    sweep_cells_in_bands(
        UMIs_per_gene_per_cell,
        participating_cell_indices,
        rows_per_band;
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
# The gene X cell UMIs (as stored, lazy or not) are read once by `sweep_cells_in_bands` for these. The sums of `y` and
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
    sweep_cells_in_bands(
        UMIs_per_gene_per_cell,
        participating_cell_indices,
        rows_per_band;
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

end  # module
