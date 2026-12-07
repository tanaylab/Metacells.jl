import Metacells.SharpenMetacells.collect_outlier_certificates
import Metacells.SharpenMetacells.compute_baseline_metacell_aggregates
import Metacells.SharpenMetacells.compute_outlier_certificates!
import Metacells.SharpenMetacells.forget_dissolved_metacells!
import Metacells.SharpenMetacells.LocalClusters
import Metacells.SharpenMetacells.new_outlier_certificates_context
import Metacells.SharpenMetacells.OutlierCertificatesContext
import Metacells.SharpenMetacells.pick_dissolved_metacells
import Metacells.SharpenMetacells.relocate_dissolved_metacell_cells!
import Metacells.SharpenMetacells.relocate_dissolved_points!

nested_test("sharpen_metacells") do
    nested_test("compute_baseline_metacell_aggregates sums totals past 32 bits") do
        local_clusters_per_block = Maybe{LocalClusters}[
            nothing,
            LocalClusters(; n_clusters = 1, block_cell_indices = [1, 2], cluster_index_per_block_cell = [1, 1]),
        ]
        total_UMIs_per_cell = UInt32[3_000_000_000, 3_000_000_000]
        total_UMIs_per_baseline_metacell, baseline_metacell_index_per_cell, first_baseline_metacell_per_block =
            compute_baseline_metacell_aggregates(local_clusters_per_block, total_UMIs_per_cell, 2)
        @test total_UMIs_per_baseline_metacell == [6_000_000_000]
        @test baseline_metacell_index_per_cell == [1, 1]
        @test first_baseline_metacell_per_block == [1, 1, 2]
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

    nested_test("pick_dissolved_metacells of a block of outliers") do
        # Block 2's metacells keep no cell, so neither survives to absorb the other's cells.
        cells_of_sharp_metacells = Vector{Int}[1:5, 6:7, 8:9]
        is_outlier_per_cell = falses(9)
        is_outlier_per_cell[6:9] .= true
        is_dissolved_per_sharp_metacell = pick_dissolved_metacells(;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell = [1, 2, 2],
            is_outlier_per_cell,
            min_cells_in_metacell = 2,
            n_blocks = 2,
        )
        @test is_dissolved_per_sharp_metacell == [false, true, true]
    end

    nested_test("compute_outlier_certificates of a later pass") do
        # Cells 1-6 are in block 1, cells 7-12 in block 2. Cell 3 has many UMIs of block 1's module 2, cell 8 of gene
        # 5, and cell 10 has none of block 2's module 1.
        UMIs_per_gene_per_cell = fill(UInt32(5), 6, 12)
        UMIs_per_gene_per_cell[4:6, 3] .= 40
        UMIs_per_gene_per_cell[5, 8] = 30
        UMIs_per_gene_per_cell[1:2, 10] .= 0
        UMIs_per_gene_per_cell = sparse(UMIs_per_gene_per_cell)
        total_UMIs_per_cell = vec(sum(UMIs_per_gene_per_cell; dims = 1))
        module_index_per_gene_per_block = [1 1; 1 1; 1 0; 2 0; 2 2; 2 2]
        parameters = (;
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell,
            min_outlier_fold = 0.5,
            min_foreign_outlier_fold = 0.5,
            outlier_UMIs_regularization = 1.0,
            outlier_min_significant_UMIs = 1,
        )

        function new_context(n_sharp_metacells::Integer)::OutlierCertificatesContext
            return new_outlier_certificates_context(;
                is_found_per_module_per_block = trues(2, 2),
                module_index_per_gene_per_block,
                name_per_block = ["B1", "B2"],
                name_per_module = ["M1", "M2"],
                n_sharp_metacells,
                n_cells = 12,
                n_genes = 6,
            )
        end

        # The first pass. Metacell 2 is dissolved into metacell 1, which leaves block 2's metacells as they were, up to
        # the order of their cells.
        later_context = new_context(4)
        compute_outlier_certificates!(
            later_context;
            cells_of_sharp_metacells = [[1, 2, 3], [4, 5, 6], [9, 8, 7], [10, 11, 12]],
            block_index_per_sharp_metacell = [1, 1, 2, 2],
            sharp_metacell_indices = 1:4,
            parameters...,
        )
        forget_dissolved_metacells!(later_context, BitVector([false, true, false, false]))

        cells_of_sharp_metacells = [[1, 2, 3, 4, 5, 6], [7, 8, 9], [10, 11, 12]]
        block_index_per_sharp_metacell = [1, 2, 2]
        compute_outlier_certificates!(
            later_context;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            sharp_metacell_indices = [1],
            parameters...,
        )
        is_modules_z_score_outlier_per_cell = falses(12)
        later_certificates = collect_outlier_certificates(
            later_context;
            cells_of_sharp_metacells,
            is_modules_z_score_outlier_per_cell,
            n_cells = 12,
        )

        full_context = new_context(3)
        compute_outlier_certificates!(
            full_context;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            sharp_metacell_indices = 1:3,
            parameters...,
        )
        full_certificates = collect_outlier_certificates(
            full_context;
            cells_of_sharp_metacells,
            is_modules_z_score_outlier_per_cell,
            n_cells = 12,
        )

        @test any(full_certificates.is_outlier_per_cell[1:6])
        @test any(full_certificates.is_outlier_per_cell[7:12])
        for field_name in fieldnames(typeof(full_certificates))
            @test getfield(later_certificates, field_name) == getfield(full_certificates, field_name)
        end
    end
end
