# Absorb a full repository of 7 cells projected on 2 metacells, given a focus repository of 3 of them, and return the
# metacell of each full cell. By default:
#
# - C1 keeps its focus metacell M1, although it was projected on M2.
# - C2 is absorbed into its projected M2.
# - C3 is deviant, and C4 is a base outlier, so neither has a metacell.
# - C5 is excluded, so it has no projected metacell, and no metacell.
# - C6 is an outlier of the focus repository, so it is absorbed into its projected M2 like any other cell.
# - C7 keeps its focus metacell M2, although its projection is deviant.
function absorbed_test_metacells(;
    projected_metacell_per_full_cell::Vector{String} = ["M2", "M2", "M1", "M1", "", "M2", "M1"],
    is_excluded_per_full_cell::Vector{Bool} = [false, false, false, false, true, false, false],
    focus_cell_names::Vector{String} = ["C7", "C1", "C6"],
    metacell_per_focus_cell::Vector{String} = ["M2", "M1", ""],
)::AbstractVector{<:AbstractString}
    full_daf = MemoryDaf(; name = "full!")
    add_axis!(full_daf, "cell", ["C$(index)" for index in 1:7])
    add_axis!(full_daf, "metacell", ["M1", "M2"])
    set_vector!(full_daf, "cell", "projected_metacell", projected_metacell_per_full_cell)
    set_vector!(full_daf, "cell", "is_excluded", is_excluded_per_full_cell)
    set_vector!(full_daf, "cell", "is_base_outlier", [false, false, false, true, false, false, false])
    set_vector!(full_daf, "cell", "is_deviant", [false, false, true, false, false, false, true])

    focus_daf = MemoryDaf(; name = "focus!")
    add_axis!(focus_daf, "cell", focus_cell_names)
    set_vector!(focus_daf, "cell", "metacell", metacell_per_focus_cell)

    compute_vector_of_metacell_per_cell_by_absorption!(; full_daf, focus_daf)
    return get_vector(full_daf, "cell", "metacell").array
end

# A random gene X cell matrix of UMIs, with an empty gene and an empty cell.
function random_UMIs_per_gene_per_cell(n_genes::Integer, n_cells::Integer)::Matrix{UInt32}
    rng = MersenneTwister(123)
    UMIs_per_gene_per_cell = UInt32[rand(rng) < 0.2 ? rand(rng, 1:9) : 0 for _ in 1:n_genes, _ in 1:n_cells]
    UMIs_per_gene_per_cell[7, :] .= 0
    UMIs_per_gene_per_cell[:, 5] .= 0
    return UMIs_per_gene_per_cell
end

# The UMIs that `sweep_cells_in_bands` visits, per gene and cell. A visit of a gene outside its band fails the test.
function swept_UMIs_per_gene_per_cell(
    UMIs_per_gene_per_cell::AbstractMatrix,
    cell_indices::AbstractVector{<:Integer},
    rows_per_band::AbstractVector{<:AbstractUnitRange{<:Integer}};
    window_entries::Integer,
)::Matrix{UInt32}
    swept = zeros(UInt32, size(UMIs_per_gene_per_cell))
    is_out_of_band_per_band = fill(false, length(rows_per_band))
    Metacells.AnalyzeCells.sweep_cells_in_bands(
        UMIs_per_gene_per_cell,
        cell_indices,
        rows_per_band;
        window_entries,
    ) do band_index, cell_index, row_index_per_entry, value_per_entry, entries
        for entry in entries
            row_index = row_index_per_entry[entry]
            is_in_band = row_index in rows_per_band[band_index]
            is_out_of_band_per_band[band_index] |= !is_in_band
            swept[row_index, cell_index] += is_in_band ? value_per_entry[entry] : 0
        end
        return nothing
    end
    @test !any(is_out_of_band_per_band)
    return swept
end

# The bytes `sweep_cells_in_bands` allocates for visiting the `cell_indices`.
function sweep_allocated_bytes(
    UMIs_per_gene_per_cell::AbstractMatrix,
    cell_indices::AbstractVector{<:Integer},
    rows_per_band::AbstractVector{<:AbstractUnitRange{<:Integer}};
    window_entries::Integer,
)::Int
    total_per_band = zeros(UInt64, length(rows_per_band))
    return @allocated Metacells.AnalyzeCells.sweep_cells_in_bands(
        UMIs_per_gene_per_cell,
        cell_indices,
        rows_per_band;
        window_entries,
    ) do band_index, _, _, value_per_entry, entries
        for entry in entries
            total_per_band[band_index] += value_per_entry[entry]
        end
        return nothing
    end
end

# Random cells in metacells and blocks, for the correlations between cells and their metacells. The UMIs of each
# metacell are the sums of its cells. The empty cell has no metacell.
function random_cells_in_metacells(;
    n_genes::Integer,
    n_cells::Integer,
    n_metacells::Integer,
    n_blocks::Integer,
)::NamedTuple
    rng = MersenneTwister(456)
    UMIs_per_gene_per_cell = random_UMIs_per_gene_per_cell(n_genes, n_cells)
    metacell_index_per_cell = [rand(rng) < 0.1 ? 0 : rand(rng, 1:n_metacells) for _ in 1:n_cells]
    metacell_index_per_cell[5] = 0
    # The last metacell has no cells.
    metacell_index_per_cell[metacell_index_per_cell .== n_metacells] .= 0
    UMIs_per_gene_per_metacell = zeros(UInt32, n_genes, n_metacells)
    for cell_index in 1:n_cells
        metacell_index = metacell_index_per_cell[cell_index]
        if metacell_index > 0
            UMIs_per_gene_per_metacell[:, metacell_index] .+= UMIs_per_gene_per_cell[:, cell_index]
        end
    end
    block_index_per_metacell = [mod1(metacell_index, n_blocks) for metacell_index in 1:n_metacells]
    own_block_index_per_cell = [
        metacell_index > 0 ? block_index_per_metacell[metacell_index] : 0 for metacell_index in metacell_index_per_cell
    ]
    is_in_neighborhood_per_own_block_per_target_block =
        [own_block == target_block || rand(rng) < 0.3 for own_block in 1:n_blocks, target_block in 1:n_blocks]
    return (
        UMIs_per_gene_per_cell = UMIs_per_gene_per_cell,
        total_UMIs_per_cell = UInt32.(vec(sum(UMIs_per_gene_per_cell; dims = 1))),
        metacell_index_per_cell = metacell_index_per_cell,
        UMIs_per_gene_per_metacell = UMIs_per_gene_per_metacell,
        total_UMIs_per_metacell = vec(sum(UMIs_per_gene_per_metacell; dims = 1)),
        own_block_index_per_cell = own_block_index_per_cell,
        is_in_neighborhood_per_own_block_per_target_block = is_in_neighborhood_per_own_block_per_target_block,
        is_punctuated_per_cell = [rand(rng) < 0.7 for _ in 1:n_cells],
        gene_index_per_correlated_gene = shuffle(rng, collect(1:3:n_genes)),
    )
end

# The Pearson correlation of two vectors, computed in two passes, or zero if either is constant.
function two_pass_correlation(xs::AbstractVector{Float64}, ys::AbstractVector{Float64})::Float64
    xs_deviations = xs .- sum(xs) / length(xs)
    ys_deviations = ys .- sum(ys) / length(ys)
    xs_variance = sum(xs_deviations .^ 2)
    ys_variance = sum(ys_deviations .^ 2)
    if xs_variance <= 1e-12 || ys_variance <= 1e-12
        return 0.0
    end
    return sum(xs_deviations .* ys_deviations) / sqrt(xs_variance * ys_variance)
end

# The correlation per correlated gene and target block between the log fractions of the cells of the target block's
# neighborhood and the (punctuated) log fractions of their metacells, gathered and computed directly. The UMIs of the
# metacells are per reference gene, whose index for each gene is `reference_gene_index_per_gene`.
function expected_correlation_per_gene_per_block(
    cells::NamedTuple,
    UMIs_per_reference_gene_per_metacell::AbstractMatrix,
    reference_gene_index_per_gene::AbstractVector{<:Integer},
    is_punctuated_per_cell::Maybe{AbstractVector{Bool}},
    regularization::AbstractFloat;
    min_block_cells::Integer = 2,
)::Matrix{Float32}
    n_genes, n_cells = size(cells.UMIs_per_gene_per_cell)
    n_target_blocks = size(cells.is_in_neighborhood_per_own_block_per_target_block, 2)
    correlation_per_gene_per_block = zeros(Float32, n_genes, n_target_blocks)
    for gene_index in cells.gene_index_per_correlated_gene, target_block in 1:n_target_blocks
        cell_log_fractions = Float64[]
        metacell_log_fractions = Float64[]
        for cell_index in 1:n_cells
            own_block = cells.own_block_index_per_cell[cell_index]
            metacell_index = cells.metacell_index_per_cell[cell_index]
            if own_block > 0 &&
               metacell_index > 0 &&
               cells.is_in_neighborhood_per_own_block_per_target_block[own_block, target_block]
                cell_UMIs = Float64(cells.UMIs_per_gene_per_cell[gene_index, cell_index])
                cell_total = Float64(cells.total_UMIs_per_cell[cell_index])
                metacell_UMIs = Float64(
                    UMIs_per_reference_gene_per_metacell[reference_gene_index_per_gene[gene_index], metacell_index],
                )
                metacell_total = Float64(cells.total_UMIs_per_metacell[metacell_index])
                if is_punctuated_per_cell === nothing || is_punctuated_per_cell[cell_index]
                    metacell_UMIs -= cell_UMIs
                    metacell_total -= cell_total
                end
                push!(cell_log_fractions, log2(cell_UMIs / cell_total + regularization))
                push!(metacell_log_fractions, log2(metacell_UMIs / metacell_total + regularization))
            end
        end
        if length(cell_log_fractions) >= min_block_cells
            correlation_per_gene_per_block[gene_index, target_block] =
                two_pass_correlation(cell_log_fractions, metacell_log_fractions)
        end
    end
    return correlation_per_gene_per_block
end

# The correlations `own_block_punctuated_correlation_per_gene_per_block!` computes.
function punctuated_correlation_per_gene_per_block(
    cells::NamedTuple,
    UMIs_per_gene_per_cell::AbstractMatrix,
    UMIs_per_gene_per_metacell::AbstractMatrix,
    is_punctuated_per_cell::Maybe{AbstractVector{Bool}},
    regularization::AbstractFloat;
    min_block_cells::Integer = 2,
)::Matrix{Float32}
    n_genes = size(UMIs_per_gene_per_cell, 1)
    n_target_blocks = size(cells.is_in_neighborhood_per_own_block_per_target_block, 2)
    correlation_per_gene_per_block = zeros(Float32, n_genes, n_target_blocks)
    own_block_punctuated_correlation_per_gene_per_block!(
        correlation_per_gene_per_block,
        cells.own_block_index_per_cell,
        cells.is_in_neighborhood_per_own_block_per_target_block,
        UMIs_per_gene_per_cell,
        cells.total_UMIs_per_cell,
        cells.metacell_index_per_cell,
        UMIs_per_gene_per_metacell,
        cells.total_UMIs_per_metacell,
        cells.gene_index_per_correlated_gene,
        regularization;
        is_punctuated_per_cell,
        min_block_cells,
    )
    return correlation_per_gene_per_block
end

# The correlations `own_block_reference_correlation_per_gene_per_block!` computes. The UMIs of the metacells are per
# reference gene, whose index for each gene is `reference_gene_index_per_gene`.
function reference_correlation_per_gene_per_block(
    cells::NamedTuple,
    UMIs_per_gene_per_cell::AbstractMatrix,
    UMIs_per_reference_gene_per_metacell::AbstractMatrix,
    reference_gene_index_per_gene::AbstractVector{<:Integer},
    regularization::AbstractFloat,
)::Matrix{Float32}
    n_genes = size(UMIs_per_gene_per_cell, 1)
    n_target_blocks = size(cells.is_in_neighborhood_per_own_block_per_target_block, 2)
    correlation_per_gene_per_block = zeros(Float32, n_genes, n_target_blocks)
    own_block_reference_correlation_per_gene_per_block!(
        correlation_per_gene_per_block,
        cells.own_block_index_per_cell,
        cells.is_in_neighborhood_per_own_block_per_target_block,
        UMIs_per_gene_per_cell,
        cells.total_UMIs_per_cell,
        cells.metacell_index_per_cell,
        UMIs_per_reference_gene_per_metacell,
        cells.total_UMIs_per_metacell,
        cells.gene_index_per_correlated_gene,
        reference_gene_index_per_gene[cells.gene_index_per_correlated_gene],
        regularization,
    )
    return correlation_per_gene_per_block
end

nested_test("analyze_cells") do
    nested_test("split_rows_into_bands") do
        weight_per_row = [1, 5, 2, 2, 8, 1, 1, 3, 0, 4]
        for n_bands in 1:12
            rows_per_band = Metacells.AnalyzeCells.split_rows_into_bands(weight_per_row, n_bands)
            @test length(rows_per_band) == n_bands
            @test vcat(collect.(rows_per_band)...) == 1:length(weight_per_row)
            @test maximum(rows -> sum(weight_per_row[rows]; init = 0), rows_per_band) <=
                  sum(weight_per_row) / n_bands + maximum(weight_per_row)
        end
    end

    nested_test("n_neighborhood_cells_per_target_block") do
        # Own blocks 1, 2 and 3 have 1, 2 and 1 cells (the fourth cell has none). Target block 1's neighborhood is own
        # blocks 1 and 2, and target block 2's is own blocks 2 and 3.
        own_block_index_per_cell = [1, 2, 2, 0, 3]
        is_in_neighborhood_per_own_block_per_target_block = Bool[1 0; 1 1; 0 1]
        @test Metacells.AnalyzeCells.n_neighborhood_cells_per_target_block(
            own_block_index_per_cell,
            is_in_neighborhood_per_own_block_per_target_block,
        ) == [3, 3]
    end

    nested_test("sweep_cells_in_bands") do
        n_genes = 200
        n_cells = 1000
        window_entries = 512
        UMIs_per_gene_per_cell = random_UMIs_per_gene_per_cell(n_genes, n_cells)
        sparse_UMIs_per_gene_per_cell = sparse(UMIs_per_gene_per_cell)
        weight_per_gene = vec(sum(UMIs_per_gene_per_cell .> 0; dims = 2))

        mktempdir() do path
            daf = FilesDaf(joinpath(path, "test.daf"), "w+"; name = "files!", packed = true)
            add_axis!(daf, "gene", ["G$(index)" for index in 1:n_genes])
            add_axis!(daf, "cell", ["C$(index)" for index in 1:n_cells])
            set_matrix!(daf, "gene", "cell", "UMIs", sparse_UMIs_per_gene_per_cell; relayout = false)
            lazy_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs"; relayout = false).array
            @test stored_entries_scratch(lazy_UMIs_per_gene_per_cell) !== nothing

            for (storage, matrix) in
                (("memory", sparse_UMIs_per_gene_per_cell), ("packed", lazy_UMIs_per_gene_per_cell))
                nested_test(storage) do
                    nested_test("bands") do
                        for n_bands in 1:Threads.nthreads()
                            rows_per_band = Metacells.AnalyzeCells.split_rows_into_bands(weight_per_gene, n_bands)
                            for cell_indices in (1:n_cells, 2:3:n_cells, Int[])
                                expected = zeros(UInt32, n_genes, n_cells)
                                expected[:, cell_indices] .= UMIs_per_gene_per_cell[:, cell_indices]
                                @test swept_UMIs_per_gene_per_cell(
                                    matrix,
                                    cell_indices,
                                    rows_per_band;
                                    window_entries,
                                ) == expected
                            end
                        end
                    end

                    nested_test("serial") do
                        rows_per_band = [1:n_genes]
                        swept_per_position = Vector{Matrix{UInt32}}(undef, 2)
                        parallel_loop_wo_rng(1:2) do position
                            @assert max_concurrent_workers() == 1
                            swept_per_position[position] =
                                swept_UMIs_per_gene_per_cell(matrix, 1:n_cells, rows_per_band; window_entries)
                            return nothing
                        end
                        @test all(==(UMIs_per_gene_per_cell), swept_per_position)
                    end

                    nested_test("failure") do
                        rows_per_band =
                            Metacells.AnalyzeCells.split_rows_into_bands(weight_per_gene, Threads.nthreads())
                        @test_throws "fail band" Metacells.AnalyzeCells.sweep_cells_in_bands(
                            matrix,
                            1:n_cells,
                            rows_per_band;
                            window_entries,
                        ) do band_index, cell_index, _, _, _
                            if band_index == length(rows_per_band) && cell_index == 500
                                error("fail band")
                            end
                            return nothing
                        end
                    end

                    nested_test("allocations") do
                        rows_per_band =
                            Metacells.AnalyzeCells.split_rows_into_bands(weight_per_gene, Threads.nthreads())
                        few_cells = 1:div(n_cells, 4)
                        sweep_allocated_bytes(matrix, few_cells, rows_per_band; window_entries)
                        sweep_allocated_bytes(matrix, 1:n_cells, rows_per_band; window_entries)
                        n_few_bytes = sweep_allocated_bytes(matrix, few_cells, rows_per_band; window_entries)
                        n_many_bytes = sweep_allocated_bytes(matrix, 1:n_cells, rows_per_band; window_entries)
                        n_extra_windows = div(nnz(sparse_UMIs_per_gene_per_cell) * 3, 4 * window_entries)
                        @test (n_many_bytes - n_few_bytes) / n_extra_windows < 64
                    end
                end
            end
        end
    end

    nested_test("own_block_punctuated_correlation_per_gene_per_block") do
        cells = random_cells_in_metacells(; n_genes = 200, n_cells = 3000, n_metacells = 60, n_blocks = 8)
        regularization = 1.0f-3
        sparse_UMIs_per_gene_per_cell = sparse(cells.UMIs_per_gene_per_cell)
        n_genes, n_cells = size(sparse_UMIs_per_gene_per_cell)

        mktempdir() do path
            daf = FilesDaf(joinpath(path, "test.daf"), "w+"; name = "files!", packed = true)
            add_axis!(daf, "gene", ["G$(index)" for index in 1:n_genes])
            add_axis!(daf, "cell", ["C$(index)" for index in 1:n_cells])
            set_matrix!(daf, "gene", "cell", "UMIs", sparse_UMIs_per_gene_per_cell; relayout = false)
            lazy_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs"; relayout = false).array
            @test stored_entries_scratch(lazy_UMIs_per_gene_per_cell) !== nothing

            for (cell_storage, UMIs_per_gene_per_cell) in
                (("memory", sparse_UMIs_per_gene_per_cell), ("packed", lazy_UMIs_per_gene_per_cell))
                nested_test(cell_storage) do
                    sparse_UMIs_per_gene_per_metacell = sparse(cells.UMIs_per_gene_per_metacell)
                    for (metacell_storage, UMIs_per_gene_per_metacell) in
                        (("sparse", sparse_UMIs_per_gene_per_metacell), ("dense", cells.UMIs_per_gene_per_metacell))
                        nested_test(metacell_storage) do
                            for (punctuation, is_punctuated_per_cell) in
                                (("all", nothing), ("some", cells.is_punctuated_per_cell))
                                nested_test(punctuation) do
                                    expected = expected_correlation_per_gene_per_block(
                                        cells,
                                        cells.UMIs_per_gene_per_metacell,
                                        1:n_genes,
                                        is_punctuated_per_cell,
                                        regularization,
                                    )
                                    @test any(!=(0), expected)
                                    nested_test("bands") do
                                        actual = punctuated_correlation_per_gene_per_block(
                                            cells,
                                            UMIs_per_gene_per_cell,
                                            UMIs_per_gene_per_metacell,
                                            is_punctuated_per_cell,
                                            regularization,
                                        )
                                        @test maximum(abs.(actual .- expected)) < 1e-4
                                    end

                                    nested_test("serial") do
                                        actual_per_position = Vector{Matrix{Float32}}(undef, 2)
                                        parallel_loop_wo_rng(1:2) do position
                                            @assert max_concurrent_workers() == 1
                                            actual_per_position[position] = punctuated_correlation_per_gene_per_block(
                                                cells,
                                                UMIs_per_gene_per_cell,
                                                UMIs_per_gene_per_metacell,
                                                is_punctuated_per_cell,
                                                regularization,
                                            )
                                            return nothing
                                        end
                                        @test all(
                                            actual -> maximum(abs.(actual .- expected)) < 1e-4,
                                            actual_per_position,
                                        )
                                    end

                                    # No neighborhood has more cells than there are, so every block is left as zero.
                                    nested_test("min_block_cells") do
                                        actual = punctuated_correlation_per_gene_per_block(
                                            cells,
                                            UMIs_per_gene_per_cell,
                                            UMIs_per_gene_per_metacell,
                                            is_punctuated_per_cell,
                                            regularization;
                                            min_block_cells = n_cells + 1,
                                        )
                                        @test all(iszero, actual)
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end

    nested_test("own_block_reference_correlation_per_gene_per_block") do
        cells = random_cells_in_metacells(; n_genes = 200, n_cells = 3000, n_metacells = 60, n_blocks = 8)
        regularization = 1.0f-3
        sparse_UMIs_per_gene_per_cell = sparse(cells.UMIs_per_gene_per_cell)
        n_genes, n_cells = size(sparse_UMIs_per_gene_per_cell)
        n_metacells = size(cells.UMIs_per_gene_per_metacell, 2)
        no_punctuation = fill(false, n_cells)

        # The reference genes are the genes in a different order, with others between them.
        rng = MersenneTwister(789)
        n_reference_genes = n_genes + 10
        reference_gene_index_per_gene = randperm(rng, n_reference_genes)[1:n_genes]
        UMIs_per_reference_gene_per_metacell = UInt32[rand(rng, 0:3) for _ in 1:n_reference_genes, _ in 1:n_metacells]
        UMIs_per_reference_gene_per_metacell[reference_gene_index_per_gene, :] .= cells.UMIs_per_gene_per_metacell

        mktempdir() do path
            daf = FilesDaf(joinpath(path, "test.daf"), "w+"; name = "files!", packed = true)
            add_axis!(daf, "gene", ["G$(index)" for index in 1:n_genes])
            add_axis!(daf, "cell", ["C$(index)" for index in 1:n_cells])
            set_matrix!(daf, "gene", "cell", "UMIs", sparse_UMIs_per_gene_per_cell; relayout = false)
            lazy_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs"; relayout = false).array
            @test stored_entries_scratch(lazy_UMIs_per_gene_per_cell) !== nothing

            for (cell_storage, UMIs_per_gene_per_cell) in
                (("memory", sparse_UMIs_per_gene_per_cell), ("packed", lazy_UMIs_per_gene_per_cell))
                nested_test(cell_storage) do
                    for (axes, metacells_gene_index_per_gene, UMIs_per_metacells_gene_per_metacell) in (
                        ("same", 1:n_genes, cells.UMIs_per_gene_per_metacell),
                        ("different", reference_gene_index_per_gene, UMIs_per_reference_gene_per_metacell),
                    )
                        nested_test(axes) do
                            expected = expected_correlation_per_gene_per_block(
                                cells,
                                UMIs_per_metacells_gene_per_metacell,
                                metacells_gene_index_per_gene,
                                no_punctuation,
                                regularization,
                            )
                            @test any(!=(0), expected)
                            for (metacell_storage, UMIs_per_gene_per_metacell) in (
                                ("sparse", sparse(UMIs_per_metacells_gene_per_metacell)),
                                ("dense", UMIs_per_metacells_gene_per_metacell),
                            )
                                nested_test(metacell_storage) do
                                    nested_test("bands") do
                                        actual = reference_correlation_per_gene_per_block(
                                            cells,
                                            UMIs_per_gene_per_cell,
                                            UMIs_per_gene_per_metacell,
                                            metacells_gene_index_per_gene,
                                            regularization,
                                        )
                                        @test maximum(abs.(actual .- expected)) < 1e-4
                                    end

                                    nested_test("serial") do
                                        actual_per_position = Vector{Matrix{Float32}}(undef, 2)
                                        parallel_loop_wo_rng(1:2) do position
                                            @assert max_concurrent_workers() == 1
                                            actual_per_position[position] = reference_correlation_per_gene_per_block(
                                                cells,
                                                UMIs_per_gene_per_cell,
                                                UMIs_per_gene_per_metacell,
                                                metacells_gene_index_per_gene,
                                                regularization,
                                            )
                                            return nothing
                                        end
                                        @test all(
                                            actual -> maximum(abs.(actual .- expected)) < 1e-4,
                                            actual_per_position,
                                        )
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end

    nested_test("compute_vector_of_metacell_per_cell_by_absorption") do
        nested_test("default") do
            @test absorbed_test_metacells() == ["M1", "M2", "", "", "", "M2", "M2"]
        end

        nested_test("!focus") do
            @test_throws "missing entry: C9" absorbed_test_metacells(; focus_cell_names = ["C7", "C1", "C9"])
        end

        nested_test("!metacell") do
            @test_throws "missing entry: M3" absorbed_test_metacells(; metacell_per_focus_cell = ["M2", "M3", ""])
        end

        nested_test("!excluded") do
            nested_test("projected") do
                @test_throws "an excluded cell has a projected metacell" absorbed_test_metacells(;
                    projected_metacell_per_full_cell = ["M2", "M2", "M1", "M1", "M1", "M2", "M1"],
                )
            end

            nested_test("kept") do
                @test_throws "an excluded cell has a focus metacell" absorbed_test_metacells(;
                    projected_metacell_per_full_cell = ["", "M2", "M1", "M1", "", "M2", "M1"],
                    is_excluded_per_full_cell = [true, false, false, false, true, false, false],
                )
            end
        end

        nested_test("!projected") do
            @test_throws "a cell to absorb has no projected metacell" absorbed_test_metacells(;
                projected_metacell_per_full_cell = ["M2", "", "M1", "M1", "", "M2", "M1"],
            )
        end
    end
end
