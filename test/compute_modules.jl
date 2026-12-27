import Metacells.AnalyzeCells.batch_cells_of_blocks!
import Metacells.AnalyzeCells.ColumnEntriesPool
import Metacells.AnalyzeCells.sweep_column_entries_into_pool!
import Metacells.AnalyzeCells.SWEEP_BYTES_OVERRIDE
import Metacells.ComputeModules.closest_column_position
import Metacells.ComputeModules.fill_is_selected_per_gene!
import Metacells.ComputeModules.fill_metacell_indices!
import Metacells.ComputeModules.fill_strongest_UMIs_per_strong_cell_per_active_cluster!
import Metacells.ComputeModules.fill_z_score_per_metacell_per_gene!
import Metacells.Workloads.call_case
import Metacells.Workloads.COMPILE_CASES
import Metacells.Workloads.open_dafs

# The pool of one sweep that keeps all the genes of the `block_cell_indices`, and the position of each cell in it.
function pool_of_block_cells(
    UMIs_per_gene_per_cell::SparseMatrixCSC{UInt32},
    block_cell_indices::AbstractVector{<:Integer},
)::Tuple{ColumnEntriesPool{UInt32}, Vector{UInt32}}
    n_genes, n_cells = size(UMIs_per_gene_per_cell)
    batch_cell_position_per_cell = zeros(UInt32, n_cells)
    indices_of_batch_cells, batch_block_position_per_batch_cell =
        batch_cells_of_blocks!(batch_cell_position_per_cell, [block_cell_indices])
    pool = ColumnEntriesPool{UInt32}(;
        n_columns = length(indices_of_batch_cells),
        n_stored_entries = nnz(UMIs_per_gene_per_cell),
        max_column_entries = maximum(diff(UMIs_per_gene_per_cell.colptr)),
        n_workers = max_worker_id(length(indices_of_batch_cells)),
    )
    sweep_column_entries_into_pool!(
        pool,
        UMIs_per_gene_per_cell;
        columns = indices_of_batch_cells,
        row_set_per_column_position = batch_block_position_per_batch_cell,
        rows_per_row_set = [1:n_genes],
        name = "test.pool_of_block_cells",
    ) do _, _, _
        return nothing
    end
    return pool, batch_cell_position_per_cell
end

# A daf with genes in two or three programs of three genes each, over eight metacells of two cells each, all in the
# environment of each of `n_blocks` blocks. The metacells are split evenly between the blocks, in order. G1 to G3 rise
# across the metacells, and G4 to G6 fall. With
# `third_program_level_per_gene_per_metacell`, G7 to G9 have these levels. The first gene of each program is its
# skeleton. The UMIs of each program are scaled by its entry of `UMIs_scale_per_program`. With `has_constant_gene`, a
# last gene has the same level in all the metacells, and is also marked as correlated with the skeletons.
function programs_daf(
    UMIs_scale_per_program::AbstractVector{<:Integer};
    third_program_level_per_gene_per_metacell::Maybe{AbstractMatrix{<:Real}} = nothing,
    has_constant_gene::Bool = false,
    n_blocks::Integer = 1,
)::MemoryDaf
    level_per_gene_per_metacell = Float32[
        1 2 3 4 5 6 7 8
        1 2 3 4 5 6 8 7
        2 1 3 4 6 5 7 8
        8 7 6 5 4 3 2 1
        8 7 6 5 4 3 1 2
        7 8 6 5 3 4 2 1
    ]
    if third_program_level_per_gene_per_metacell !== nothing
        level_per_gene_per_metacell = vcat(level_per_gene_per_metacell, third_program_level_per_gene_per_metacell)
    end
    n_program_genes = size(level_per_gene_per_metacell, 1)
    @assert length(UMIs_scale_per_program) == div(n_program_genes, 3)
    UMIs_scale_per_gene = repeat(UMIs_scale_per_program; inner = 3)
    if has_constant_gene
        level_per_gene_per_metacell = vcat(level_per_gene_per_metacell, fill(Float32(4), 1, 8))
        push!(UMIs_scale_per_gene, UMIs_scale_per_program[1])
    end
    n_genes = size(level_per_gene_per_metacell, 1)

    daf = MemoryDaf(; name = "modules!")
    add_axis!(daf, "gene", ["G$(gene_index)" for gene_index in 1:n_genes])
    add_axis!(daf, "metacell", ["M$(metacell_index)" for metacell_index in 1:8])
    add_axis!(daf, "cell", ["C$(cell_index)" for cell_index in 1:16])
    add_axis!(daf, "block", ["B$(block_index)" for block_index in 1:n_blocks])
    set_vector!(daf, "gene", "is_lateral", fill(false, n_genes))
    set_vector!(
        daf,
        "gene",
        "is_skeleton",
        [gene_index <= n_program_genes && mod(gene_index, 3) == 1 for gene_index in 1:n_genes],
    )
    metacell_index_per_cell = [div(cell_index + 1, 2) for cell_index in 1:16]
    set_vector!(daf, "cell", "metacell", ["M$(metacell_index)" for metacell_index in metacell_index_per_cell])
    set_vector!(daf, "metacell", "block", ["B$(div((metacell_index - 1) * n_blocks, 8) + 1)" for metacell_index in 1:8])
    UMIs_per_gene_per_cell = UInt32.(UMIs_scale_per_gene .* level_per_gene_per_metacell[:, metacell_index_per_cell])
    set_matrix!(daf, "gene", "cell", "UMIs", sparse(UMIs_per_gene_per_cell))
    set_matrix!(daf, "metacell", "block", "is_in_environment", trues(8, n_blocks))
    set_matrix!(daf, "gene", "block", "is_environment_marker", trues(n_genes, n_blocks))
    set_matrix!(daf, "gene", "block", "is_environment_distinct", trues(n_genes, n_blocks))
    set_matrix!(daf, "gene", "block", "is_correlated_with_skeleton_in_environment", trues(n_genes, n_blocks))
    set_matrix!(daf, "gene", "metacell", "log_linear_fraction", log2.(level_per_gene_per_metacell ./ 100))
    return daf
end

nested_test("compute_modules") do
    nested_test("fill_metacell_indices of a sparse mask") do
        # The mask stores a `false` for metacell 3, which is skipped like the unstored ones.
        is_in_metacells_per_metacell = SparseVector(6, [2, 3, 5], [true, false, true])
        metacell_index_per_max_position = zeros(Int, 6)
        @test fill_metacell_indices!(metacell_index_per_max_position, is_in_metacells_per_metacell) == [2, 5]
    end

    nested_test("compute_blocks_modules needs at least one strong cell") do
        daf = MemoryDaf(; name = "modules!")
        add_axis!(daf, "gene", ["G1", "G2"])
        add_axis!(daf, "cell", ["C1", "C2", "C3"])
        add_axis!(daf, "metacell", ["M1"])
        add_axis!(daf, "block", ["B1"])
        set_vector!(daf, "gene", "is_lateral", [false, false])
        set_vector!(daf, "gene", "is_skeleton", [true, false])
        set_matrix!(daf, "gene", "cell", "UMIs", sparse(UInt32[1 2 3; 4 5 6]))
        set_vector!(daf, "cell", "metacell", ["M1", "M1", "M1"])
        set_vector!(daf, "metacell", "block", ["B1"])
        set_matrix!(daf, "metacell", "block", "is_in_environment", trues(1, 1))
        set_matrix!(daf, "gene", "block", "is_environment_marker", trues(2, 1))
        set_matrix!(daf, "gene", "block", "is_environment_distinct", trues(2, 1))
        set_matrix!(daf, "gene", "block", "is_correlated_with_skeleton_in_environment", trues(2, 1))
        set_matrix!(daf, "gene", "metacell", "log_linear_fraction", Float32[-1; -2;;])
        @test_throws "min_strong_cells > 0" compute_blocks_modules!(daf; min_strong_cells = 0)
    end

    nested_test("compute_blocks_modules dissolves a weak program") do
        # The second strongest cell of G1 to G3 has 230 UMIs of them, and that of G4 to G6 has 23.
        daf = programs_daf([10, 1])
        compute_blocks_modules!(
            daf;
            max_clusters = 2,
            min_strong_cells = 2,
            min_strong_UMIs = 100,
            module_status = true,
            rng = MersenneTwister(123),
        )
        @test axis_vector(daf, "module") == ["G1.MOD"]
        @test get_matrix(daf, "gene", "block", "module")[:, "B1"] == ["G1.MOD", "G1.MOD", "G1.MOD", "", "", ""]
        module_status_per_gene = get_matrix(daf, "gene", "block", "module_status")[:, "B1"]
        @test all(occursin.(",weak_cluster", module_status_per_gene[4:6]))
    end

    nested_test("compute_blocks_modules needs min_strong_cells cells in each block") do
        # Each block has 8 cells, and its environment has 16.
        daf = programs_daf([10, 10]; n_blocks = 2)
        @test_throws "the block: B1 has fewer than 9 cells" compute_blocks_modules!(
            daf;
            max_clusters = 2,
            min_strong_cells = 9,
            min_strong_UMIs = 1,
            rng = MersenneTwister(123),
        )
    end

    nested_test("compute_blocks_modules tests the strong UMIs in the block's own cells") do
        # B1 has the cells of M1 to M4, and B2 those of M5 to M8. The second strongest cell of B1 has 120 UMIs of G1 to
        # G3, and 23 of G4 to G6. That of B2 has 230 and 11. Over all the 16 cells of the environment, G4 to G6 would
        # have 23 in B2 too.
        daf = programs_daf([10, 1]; n_blocks = 2)
        compute_blocks_modules!(
            daf;
            max_clusters = 2,
            min_strong_cells = 2,
            min_strong_UMIs = 15,
            module_status = true,
            rng = MersenneTwister(123),
        )
        @test axis_vector(daf, "module") == ["G1.MOD", "G4.MOD"]
        @test get_matrix(daf, "gene", "block", "module")[:, "B1"] ==
              ["G1.MOD", "G1.MOD", "G1.MOD", "G4.MOD", "G4.MOD", "G4.MOD"]
        @test get_matrix(daf, "gene", "block", "module")[:, "B2"] == ["G1.MOD", "G1.MOD", "G1.MOD", "", "", ""]
        @test get_matrix(daf, "module", "block", "is_found") == Bool[1 1; 1 0]
        module_status_per_gene = get_matrix(daf, "gene", "block", "module_status")[:, "B2"]
        @test all(occursin.(",weak_cluster", module_status_per_gene[4:6]))
    end

    nested_test("compute_blocks_modules takes a block of exactly min_strong_cells cells") do
        # The block has 16 cells. The weakest of them has 40 UMIs of G1 to G3, and 3 of G4 to G6.
        daf = programs_daf([10, 1])
        compute_blocks_modules!(
            daf;
            max_clusters = 2,
            min_strong_cells = 16,
            min_strong_UMIs = 5,
            rng = MersenneTwister(123),
        )
        @test axis_vector(daf, "module") == ["G1.MOD"]
    end

    nested_test("compute_blocks_modules keeps the strong UMIs of the remaining programs") do
        # G7 to G9 peak in the middle, and don't correlate with G1 or G4. Their second strongest cell has 24 UMIs of
        # them, and is dissolved first. That of G1 to G3 has 46, which is enough.
        daf = programs_daf(
            [2, 10, 1];
            third_program_level_per_gene_per_metacell = [
                1 2 4 8 8 4 2 1
                1 2 4 8 7 4 2 1
                2 1 4 8 8 4 1 2
            ],
        )
        compute_blocks_modules!(
            daf;
            max_clusters = 3,
            min_strong_cells = 2,
            min_strong_UMIs = 40,
            module_status = true,
            rng = MersenneTwister(123),
        )
        @test sort(axis_vector(daf, "module")) == ["G1.MOD", "G4.MOD"]
        @test get_matrix(daf, "gene", "block", "module")[:, "B1"] ==
              ["G1.MOD", "G1.MOD", "G1.MOD", "G4.MOD", "G4.MOD", "G4.MOD", "", "", ""]
        module_status_per_gene = get_matrix(daf, "gene", "block", "module_status")[:, "B1"]
        @test all(occursin.(",weak_cluster", module_status_per_gene[7:9]))
    end

    nested_test("compute_blocks_modules counts the UMIs of joined genes") do
        # G7 to G9 step up in the middle, and correlate with G1. Their second strongest cell has 24 UMIs of them, and is
        # dissolved first. Then they join G1, whose second strongest cell has 46 UMIs of G1 to G3 and 70 with them.
        daf = programs_daf(
            [2, 10, 1];
            third_program_level_per_gene_per_metacell = [
                1 1 1 1 8 8 8 8
                1 1 1 2 8 8 8 8
                1 1 2 1 8 8 8 8
            ],
        )
        compute_blocks_modules!(
            daf;
            max_clusters = 3,
            min_strong_cells = 2,
            min_strong_UMIs = 60,
            module_status = true,
            rng = MersenneTwister(123),
        )
        @test sort(axis_vector(daf, "module")) == ["G1.MOD", "G4.MOD"]
        @test get_matrix(daf, "gene", "block", "module")[:, "B1"] ==
              ["G1.MOD", "G1.MOD", "G1.MOD", "G4.MOD", "G4.MOD", "G4.MOD", "G1.MOD", "G1.MOD", "G1.MOD"]
        module_status_per_gene = get_matrix(daf, "gene", "block", "module_status")[:, "B1"]
        @test all(occursin.(",joined(G1)", module_status_per_gene[7:9]))
    end

    nested_test("compute_blocks_modules finds a module per program") do
        daf = programs_daf([10, 10])
        compute_blocks_modules!(
            daf;
            max_clusters = 2,
            min_strong_cells = 2,
            min_strong_UMIs = 1,
            module_status = true,
            rng = MersenneTwister(123),
        )
        @test sort(axis_vector(daf, "module")) == ["G1.MOD", "G4.MOD"]
        @test get_matrix(daf, "gene", "block", "module")[:, "B1"] ==
              ["G1.MOD", "G1.MOD", "G1.MOD", "G4.MOD", "G4.MOD", "G4.MOD"]
        @test all(get_matrix(daf, "module", "block", "is_found"))
        @test has_matrix(daf, "gene", "block", "module_status")
    end

    nested_test("compute_blocks_modules leaves out a gene that doesn't vary in the environment") do
        daf = programs_daf([10, 10]; has_constant_gene = true)
        compute_blocks_modules!(
            daf;
            max_clusters = 2,
            min_strong_cells = 2,
            min_strong_UMIs = 1,
            module_status = true,
            rng = MersenneTwister(123),
        )
        @test sort(axis_vector(daf, "module")) == ["G1.MOD", "G4.MOD"]
        @test get_matrix(daf, "gene", "block", "module")[:, "B1"] ==
              ["G1.MOD", "G1.MOD", "G1.MOD", "G4.MOD", "G4.MOD", "G4.MOD", ""]
    end

    nested_test("compute_blocks_modules in batches of one block computes the same") do
        compile_case = only(filter(compile_case -> compile_case.name == "compute_blocks_modules!", COMPILE_CASES))
        mktempdir() do directory
            whole_daf = nothing
            for storage in ("memory", "packed")
                for bytes_override in (nothing, 1)
                    case_directory = mkpath(joinpath(directory, "$(storage).$(bytes_override)"))
                    daf_per_name = open_dafs(compile_case, storage, case_directory)
                    SWEEP_BYTES_OVERRIDE[] = bytes_override
                    try
                        call_case(compile_case, daf_per_name)
                    finally
                        SWEEP_BYTES_OVERRIDE[] = nothing
                    end
                    daf = only(values(daf_per_name))
                    if whole_daf === nothing
                        whole_daf = daf
                    else
                        @test axis_vector(daf, "module") == axis_vector(whole_daf, "module")
                        @test get_vector(daf, "module", "gene.anchor").array ==
                              get_vector(whole_daf, "module", "gene.anchor").array
                        @test get_matrix(daf, "module", "block", "is_found").array ==
                              get_matrix(whole_daf, "module", "block", "is_found").array
                        @test get_matrix(daf, "gene", "block", "module").array ==
                              get_matrix(whole_daf, "gene", "block", "module").array
                    end
                end
            end
        end
    end

    nested_test("fill_strongest_UMIs_per_strong_cell_per_active_cluster gives the strong cells' quantile") do
        rng = MersenneTwister(123)
        n_genes = 30
        n_cells = 200
        n_strong_cells = 12
        UMIs_per_gene_per_cell =
            sparse(UInt32.(rand(rng, 0:3, n_genes, n_cells) .* (rand(rng, n_genes, n_cells) .< 0.3)))
        active_position_per_gene = [gene_index % 4 for gene_index in 1:n_genes]
        block_cell_indices = collect(1:2:n_cells)
        pool, batch_cell_position_per_cell = pool_of_block_cells(UMIs_per_gene_per_cell, block_cell_indices)
        strongest_UMIs_per_strong_cell_per_active_cluster = Matrix{UInt32}(undef, n_strong_cells, 3)
        fill_strongest_UMIs_per_strong_cell_per_active_cluster!(;
            strongest_UMIs_per_strong_cell_per_active_cluster,
            UMIs_per_active_cluster = Vector{UInt32}(undef, 3),
            active_position_per_local_gene = active_position_per_gene,
            pool,
            block_cell_indices,
            batch_cell_position_per_cell,
        )
        n_block_cells = length(block_cell_indices)
        for active_position in 1:3
            UMIs_per_block_cell = vec(
                sum(UMIs_per_gene_per_cell[active_position_per_gene .== active_position, block_cell_indices]; dims = 1),
            )
            @test strongest_UMIs_per_strong_cell_per_active_cluster[:, active_position] ==
                  sort(UMIs_per_block_cell)[(end - n_strong_cells + 1):end]
            @test strongest_UMIs_per_strong_cell_per_active_cluster[1, active_position] ==
                  quantile(Float64.(UMIs_per_block_cell), 1 - (n_strong_cells - 1) / (n_block_cells - 1))
        end
    end

    nested_test("fill_strongest_UMIs_per_strong_cell_per_active_cluster takes exactly n_strong_cells cells") do
        rng = MersenneTwister(123)
        n_genes = 30
        n_strong_cells = 12
        UMIs_per_gene_per_cell = sparse(UInt32.(rand(rng, 0:3, n_genes, n_strong_cells)))
        active_position_per_gene = [gene_index % 4 for gene_index in 1:n_genes]
        block_cell_indices = collect(1:n_strong_cells)
        pool, batch_cell_position_per_cell = pool_of_block_cells(UMIs_per_gene_per_cell, block_cell_indices)
        strongest_UMIs_per_strong_cell_per_active_cluster = Matrix{UInt32}(undef, n_strong_cells, 3)
        fill_strongest_UMIs_per_strong_cell_per_active_cluster!(;
            strongest_UMIs_per_strong_cell_per_active_cluster,
            UMIs_per_active_cluster = Vector{UInt32}(undef, 3),
            active_position_per_local_gene = active_position_per_gene,
            pool,
            block_cell_indices,
            batch_cell_position_per_cell,
        )
        for active_position in 1:3
            UMIs_per_cell = vec(sum(UMIs_per_gene_per_cell[active_position_per_gene .== active_position, :]; dims = 1))
            @test strongest_UMIs_per_strong_cell_per_active_cluster[:, active_position] == sort(UMIs_per_cell)
        end
    end

    nested_test("fill_z_score_per_metacell_per_gene sums in float64") do
        # Values near 1000: in `Float32`, the rounding of their mean is a large part of their spread.
        rng = MersenneTwister(123)
        log_fraction_per_metacell_per_gene = Float32.(1000 .+ 0.01 .* randn(rng, 300, 6))
        metacell_indices = collect(300:-2:2)
        gene_indices = [5, 2, 3]
        z_score_per_metacell_per_gene = Matrix{Float32}(undef, length(metacell_indices), length(gene_indices))
        fill_z_score_per_metacell_per_gene!(
            z_score_per_metacell_per_gene,
            log_fraction_per_metacell_per_gene,
            metacell_indices,
            gene_indices,
        )
        values = Float64.(log_fraction_per_metacell_per_gene[metacell_indices, gene_indices])
        means = sum(values; dims = 1) ./ size(values, 1)
        stds = sqrt.(sum((values .- means) .^ 2; dims = 1) ./ (size(values, 1) - 1))
        @test maximum(abs.(z_score_per_metacell_per_gene .- (values .- means) ./ stds)) < 1e-5
    end

    # `UInt8` indices from 128 up are gathered as they are, not as negative numbers.
    nested_test("fill_z_score_per_metacell_per_gene takes narrow unsigned indices") do
        rng = MersenneTwister(123)
        log_fraction_per_metacell_per_gene = Float32.(randn(rng, 250, 4))
        metacell_indices = collect(250:-2:2)
        gene_indices = [4, 1]
        expected = Matrix{Float32}(undef, length(metacell_indices), length(gene_indices))
        fill_z_score_per_metacell_per_gene!(
            expected,
            log_fraction_per_metacell_per_gene,
            metacell_indices,
            gene_indices,
        )
        z_score_per_metacell_per_gene = similar(expected)
        fill_z_score_per_metacell_per_gene!(
            z_score_per_metacell_per_gene,
            log_fraction_per_metacell_per_gene,
            UInt8.(metacell_indices),
            gene_indices,
        )
        @test z_score_per_metacell_per_gene == expected
    end

    nested_test("closest_column_position") do
        value_per_row_per_column = Float32[0 1 1 1000.25; 0 0 1 1000]
        value_per_row = Float32[1000, 1000.5]
        @test closest_column_position(value_per_row, value_per_row_per_column, [1, 2, 4, 3]) == 3
        @test closest_column_position(Float32[0.5, 0], value_per_row_per_column, [3, 2, 1]) == 2
    end

    nested_test("fill_is_selected_per_gene") do
        is_lateral_per_gene = [true, false, true, false, true]
        is_in_column_per_gene = [true, true, false, false, true]
        is_selected_per_gene = Vector{Bool}(undef, 5)

        nested_test("dense") do
            fill_is_selected_per_gene!(
                is_selected_per_gene,
                is_in_column_per_gene,
                is_lateral_per_gene;
                is_lateral = true,
            )
            @test is_selected_per_gene == [true, false, false, false, true]
            fill_is_selected_per_gene!(
                is_selected_per_gene,
                is_in_column_per_gene,
                is_lateral_per_gene;
                is_lateral = false,
            )
            @test is_selected_per_gene == [false, true, false, false, false]
        end

        nested_test("sparse") do
            is_in_column_per_gene_per_block = sparse(reshape(is_in_column_per_gene, 5, 1))
            @views is_in_sparse_column_per_gene = is_in_column_per_gene_per_block[:, 1]
            fill_is_selected_per_gene!(
                is_selected_per_gene,
                is_in_sparse_column_per_gene,
                is_lateral_per_gene;
                is_lateral = true,
            )
            @test is_selected_per_gene == [true, false, false, false, true]
            fill_is_selected_per_gene!(
                is_selected_per_gene,
                is_in_sparse_column_per_gene,
                is_lateral_per_gene;
                is_lateral = false,
            )
            @test is_selected_per_gene == [false, true, false, false, false]
        end
    end
end
