import Metacells.SharpenMetacells.compute_baseline_metacell_aggregates
import Metacells.SharpenMetacells.LocalClusters
import Metacells.SharpenMetacells.pick_dissolved_metacells
import Metacells.SharpenMetacells.relocate_dissolved_metacell_cells!
import Metacells.SharpenMetacells.relocate_dissolved_points!
import Metacells.SharpenMetacells.UMIs_per_pertinent_marker_per_block_cell

nested_test("sharpen_metacells") do
    nested_test("compute_baseline_metacell_aggregates sums totals past 32 bits") do
        local_clusters_per_block = Maybe{LocalClusters}[
            nothing,
            LocalClusters(; n_clusters = 1, block_cell_indices = [1, 2], cluster_index_per_block_cell = [1, 1]),
        ]
        sparse_UMIs_per_cell_per_gene = sparse(UInt32[1; 2;;])
        total_UMIs_per_cell = UInt32[3_000_000_000, 3_000_000_000]
        total_UMIs_per_baseline_metacell, _, _, _ = compute_baseline_metacell_aggregates(
            local_clusters_per_block,
            sparse_UMIs_per_cell_per_gene,
            total_UMIs_per_cell,
            1,
            2,
        )
        @test total_UMIs_per_baseline_metacell == [6_000_000_000]
    end

    nested_test("relocate_dissolved_points sums the centers in float64") do
        # A large cluster at 1000, a small one at 1003, and a dissolved point at 1001, nearer the large one. Summed in
        # `Float32`, the large cluster's center drifts far enough to move the point to the small one.
        n_large_points = 1_000_000
        value_per_dim_per_point = Float32[fill(1000.0f0, 1, n_large_points) fill(1003.0f0, 1, 10) 1001.0f0]
        cluster_index_per_point = [fill(1, n_large_points); fill(2, 10); 3]
        relocate_dissolved_points!(;
            cluster_index_per_point,
            value_per_dim_per_point,
            is_dissolved_per_cluster = [false, false, true],
            is_center_per_point = trues(n_large_points + 11),
        )
        @test cluster_index_per_point[end] == 1
    end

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

    nested_test("relocate_dissolved_metacell_cells with no survivor") do
        cells_of_sharp_metacells = Vector{Int}[[1, 2], [3, 4]]
        block_index_per_sharp_metacell = [1, 2]
        relocate_dissolved_metacell_cells!(;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            is_dissolved_per_sharp_metacell = BitVector([false, true]),
            is_outlier_per_cell = falses(4),
            block_cell_indices_per_block = [[1, 2], [3, 4]],
            z_score_per_found_module_per_block_cell_per_block = [Float32[0 1], Float32[5 6]],
            n_cells = 4,
            n_blocks = 2,
        )
        @test cells_of_sharp_metacells == [[1, 2]]
        @test block_index_per_sharp_metacell == [1]
    end

    nested_test("pick_dissolved_metacells") do
        # Block 1 keeps its large metacell. Block 2's single metacell is too small. Block 3's metacells are all too
        # small, so its largest gets a chance.
        cells_of_sharp_metacells = Vector{Int}[1:5, 6:7, 8:10, 11:12, 13:15]
        is_dissolved_per_sharp_metacell = pick_dissolved_metacells(;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell = [1, 1, 2, 3, 3],
            is_outlier_per_cell = falses(15),
            min_cells_in_metacell = 4,
            n_blocks = 3,
        )
        @test is_dissolved_per_sharp_metacell == [false, true, true, true, false]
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
