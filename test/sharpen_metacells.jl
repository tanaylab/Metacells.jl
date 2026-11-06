import Metacells.SharpenMetacells.relocate_dissolved_metacell_cells!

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
end
