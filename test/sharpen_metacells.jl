import Metacells.SharpenMetacells.relocate_dissolved_metacell_cells!
import Metacells.SharpenMetacells.UMIs_per_pertinent_marker_per_block_cell

nested_test("sharpen_metacells") do
    nested_test("relocate_dissolved_metacell_cells") do
        cells_of_sharp_metacells = Vector{Int}[[1, 2], [3, 4], [5, 6]]
        block_index_per_sharp_metacell = [1, 1, 1]
        relocate_dissolved_metacell_cells!(;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            is_dissolved_per_sharp_metacell = BitVector([false, false, true]),
            is_outlier_per_cell = falses(6),
            block_cell_indices_per_block = [[1, 2, 3, 4, 5, 6]],
            z_score_per_found_module_per_block_cell_per_block = [Float32[0 0 10 10 9 1]],
            n_cells = 6,
            n_blocks = 1,
        )
        @test cells_of_sharp_metacells == [[1, 2, 6], [3, 4, 5]]
        @test block_index_per_sharp_metacell == [1, 1]
    end

    nested_test("UMIs_per_pertinent_marker_per_block_cell") do
        rng = MersenneTwister(123456)
        sparse_UMIs_per_cell_per_gene = sprand(rng, UInt32, 200, 30, 0.2)
        sparse_UMIs_per_cell_per_gene[:, 7] .= 0
        sparse_UMIs_per_cell_per_gene[5, :] .= 0
        dropzeros!(sparse_UMIs_per_cell_per_gene)
        block_cell_indices = sort(randperm(rng, 200)[1:50])
        push!(block_cell_indices, 5)
        sort!(block_cell_indices)
        unique!(block_cell_indices)
        gene_index_per_pertinent_marker = [3, 7, 8, 12, 29]
        actual_UMIs_per_pertinent_marker_per_block_cell = UMIs_per_pertinent_marker_per_block_cell(;
            sparse_UMIs_per_cell_per_gene,
            block_cell_indices,
            gene_index_per_pertinent_marker,
        )
        expected_UMIs_per_pertinent_marker_per_block_cell = SparseMatrixCSC(
            transpose(sparse_UMIs_per_cell_per_gene[block_cell_indices, gene_index_per_pertinent_marker]),
        )
        @test actual_UMIs_per_pertinent_marker_per_block_cell isa typeof(sparse_UMIs_per_cell_per_gene)
        @test size(actual_UMIs_per_pertinent_marker_per_block_cell) ==
              size(expected_UMIs_per_pertinent_marker_per_block_cell)
        @test actual_UMIs_per_pertinent_marker_per_block_cell.colptr ==
              expected_UMIs_per_pertinent_marker_per_block_cell.colptr
        @test rowvals(actual_UMIs_per_pertinent_marker_per_block_cell) ==
              rowvals(expected_UMIs_per_pertinent_marker_per_block_cell)
        @test nonzeros(actual_UMIs_per_pertinent_marker_per_block_cell) ==
              nonzeros(expected_UMIs_per_pertinent_marker_per_block_cell)
        @test nnz(actual_UMIs_per_pertinent_marker_per_block_cell) > 0
    end
end
