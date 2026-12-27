import Metacells.AnalyzeCells.regularized_log_fraction
import Metacells.AnalyzeCells.SWEEP_BYTES_OVERRIDE
import Metacells.SharpenMetacells.BlockRuns
import Metacells.SharpenMetacells.chunk_instances
import Metacells.SharpenMetacells.ChunkedGeneInstances
import Metacells.SharpenMetacells.collect_outlier_certificates
import Metacells.SharpenMetacells.compute_baseline_metacell_aggregates
import Metacells.SharpenMetacells.compute_block_indirection
import Metacells.SharpenMetacells.compute_outlier_certificates!
import Metacells.SharpenMetacells.DeltaCorrelationContext
import Metacells.SharpenMetacells.fill_walkable_block_fixed_values!
import Metacells.SharpenMetacells.fixed_values_view
import Metacells.SharpenMetacells.DispersionContext
import Metacells.SharpenMetacells.DispersionScratches
import Metacells.SharpenMetacells.forget_dissolved_metacells!
import Metacells.SharpenMetacells.GroupSumsScratch
import Metacells.SharpenMetacells.is_outlier_fold
import Metacells.SharpenMetacells.KmeansSizesBuffers
import Metacells.SharpenMetacells.KmeansSolution
import Metacells.SharpenMetacells.LocalClusters
import Metacells.SharpenMetacells.new_outlier_certificates_context
import Metacells.SharpenMetacells.outlier_fold
import Metacells.SharpenMetacells.OutlierCertificatesContext
import Metacells.SharpenMetacells.penalty
import Metacells.SharpenMetacells.pick_dissolved_metacells
import Metacells.SharpenMetacells.populate_candidate_scratches!
import Metacells.SharpenMetacells.relocate_dissolved_metacell_cells!
import Metacells.SharpenMetacells.relocate_dissolved_points!
import Metacells.SharpenMetacells.rerun_kmeans!
import Metacells.SharpenMetacells.SolutionCandidate
import Metacells.SharpenMetacells.sum_UMIs_per_gene_per_sharp_metacell!
import Metacells.SharpenMetacells.walk_split!
import Metacells.Workloads.call_case
import Metacells.Workloads.COMPILE_CASES
import Metacells.Workloads.open_dafs

# Sum the UMIs per gene of the `sharp_metacell_indices`, then test their cells for outliers.
function sum_and_compute_outlier_certificates!(
    context::OutlierCertificatesContext;
    cells_of_sharp_metacells::AbstractVector{<:AbstractVector{<:Integer}},
    sharp_metacell_indices::AbstractVector{<:Integer},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    is_modules_z_score_outlier_per_cell::AbstractVector{Bool} = falses(size(UMIs_per_gene_per_cell, 2)),
    parameters...,
)::Nothing
    sum_UMIs_per_gene_per_sharp_metacell!(
        context;
        cells_of_sharp_metacells,
        sharp_metacell_indices,
        UMIs_per_gene_per_cell,
    )
    compute_outlier_certificates!(
        context;
        cells_of_sharp_metacells,
        sharp_metacell_indices,
        UMIs_per_gene_per_cell,
        is_modules_z_score_outlier_per_cell,
        parameters...,
    )
    return nothing
end

nested_test("sharpen_metacells") do
    nested_test("sweeps of one block or metacell compute the same") do
        compile_case = only(filter(compile_case -> compile_case.name == "sharpen_metacells!", COMPILE_CASES))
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
                    swept_daf = daf_per_name["sharp_daf"]
                    if whole_daf === nothing
                        whole_daf = swept_daf
                    else
                        for axis in axes_set(whole_daf)
                            @test axis_vector(swept_daf, axis) == axis_vector(whole_daf, axis)
                            for name in vectors_set(whole_daf, axis)
                                @test get_vector(swept_daf, axis, name).array == get_vector(whole_daf, axis, name).array
                            end
                        end
                        @test get_matrix(swept_daf, "gene", "metacell", "UMIs").array ==
                              get_matrix(whole_daf, "gene", "metacell", "UMIs").array
                    end
                end
            end
        end
    end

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
        total_UMIs_per_cell = UInt32.(vec(sum(UMIs_per_gene_per_cell; dims = 1)))
        module_index_per_gene_per_block = [1 1; 1 1; 1 0; 2 0; 2 2; 2 2]
        parameters = (;
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell,
            min_outlier_fold = 0.5,
            min_foreign_outlier_fold = 1.0,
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
                max_chunk_instances = 3,
            )
        end

        # The first pass. Metacell 2 is dissolved into metacell 1, which leaves block 2's metacells as they were, up to
        # the order of their cells.
        later_context = new_context(4)
        sum_and_compute_outlier_certificates!(
            later_context;
            cells_of_sharp_metacells = [[1, 2, 3], [4, 5, 6], [9, 8, 7], [10, 11, 12]],
            block_index_per_sharp_metacell = [1, 1, 2, 2],
            sharp_metacell_indices = 1:4,
            parameters...,
        )
        forget_dissolved_metacells!(later_context, BitVector([false, true, false, false]))

        cells_of_sharp_metacells = [[1, 2, 3, 4, 5, 6], [7, 8, 9], [10, 11, 12]]
        block_index_per_sharp_metacell = [1, 2, 2]
        sum_and_compute_outlier_certificates!(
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
        sum_and_compute_outlier_certificates!(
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

        # Batches of one metacell.
        batched_context = new_context(3)
        SWEEP_BYTES_OVERRIDE[] = 1
        try
            sum_and_compute_outlier_certificates!(
                batched_context;
                cells_of_sharp_metacells,
                block_index_per_sharp_metacell,
                sharp_metacell_indices = 1:3,
                parameters...,
            )
        finally
            SWEEP_BYTES_OVERRIDE[] = nothing
        end
        batched_certificates = collect_outlier_certificates(
            batched_context;
            cells_of_sharp_metacells,
            is_modules_z_score_outlier_per_cell,
            n_cells = 12,
        )

        @test any(full_certificates.is_outlier_per_cell[1:6])
        @test any(full_certificates.is_outlier_per_cell[7:12])
        for field_name in fieldnames(typeof(full_certificates))
            @test getfield(later_certificates, field_name) == getfield(full_certificates, field_name)
            @test getfield(batched_certificates, field_name) == getfield(full_certificates, field_name)
        end

        # The UMIs per gene of each metacell are those of its cells which aren't outliers.
        for (sharp_metacell_index, cell_indices) in enumerate(cells_of_sharp_metacells)
            kept_cell_indices = filter(cell_index -> !full_certificates.is_outlier_per_cell[cell_index], cell_indices)
            kept_UMIs_per_gene = vec(sum(UMIs_per_gene_per_cell[:, kept_cell_indices]; dims = 2))
            for context in (later_context, full_context, batched_context)
                @test context.UMIs_per_gene_per_sharp_metacell[:, sharp_metacell_index] == kept_UMIs_per_gene
            end
        end

        # Each cell's certificate, testing every module instance in order, with no chunks.
        for (sharp_metacell_index, cell_indices) in enumerate(cells_of_sharp_metacells)
            metacell_block_index = block_index_per_sharp_metacell[sharp_metacell_index]
            metacell_total_UMIs = sum(total_UMIs_per_cell[cell_indices])
            for cell_index in cell_indices
                cell_total_UMIs = total_UMIs_per_cell[cell_index]
                certificate = ("", "", 0.0f0, UInt32(0))
                certificate_fold = 0.0
                for block_index in 1:2, module_index in 1:2
                    gene_indices = findall(==(module_index), module_index_per_gene_per_block[:, block_index])
                    module_UMIs = sum(UMIs_per_gene_per_cell[gene_indices, cell_indices])
                    actual_UMIs = sum(UMIs_per_gene_per_cell[gene_indices, cell_index])
                    expected_UMIs =
                        (module_UMIs - actual_UMIs) * (cell_total_UMIs / (metacell_total_UMIs - cell_total_UMIs))
                    min_fold_ratio = exp2(block_index == metacell_block_index ? 0.5 : 1.0)
                    if is_outlier_fold(actual_UMIs, expected_UMIs, min_fold_ratio, 1.0, 1)
                        fold = outlier_fold(; actual_UMIs, expected_UMIs, outlier_UMIs_regularization = 1.0)
                        if fold > certificate_fold
                            certificate_fold = fold
                            certificate =
                                ("B$(block_index)", "M$(module_index)", Float32(expected_UMIs), UInt32(actual_UMIs))
                        end
                    end
                end
                @test (
                    full_certificates.by_prev_block_name_per_cell[cell_index],
                    full_certificates.by_prev_module_name_per_cell[cell_index],
                    full_certificates.expected_UMIs_per_cell[cell_index],
                    full_certificates.actual_UMIs_per_cell[cell_index],
                ) == certificate
            end
        end
    end

    nested_test("compute_outlier_certificates of a module past 32 bits") do
        # Each gene's UMIs over the metacell fit `UInt32`, but the module of both genes doesn't.
        context = new_outlier_certificates_context(;
            is_found_per_module_per_block = trues(1, 1),
            module_index_per_gene_per_block = reshape([1, 1], 2, 1),
            name_per_block = ["B1"],
            name_per_module = ["M1"],
            n_sharp_metacells = 1,
            n_cells = 2,
            n_genes = 2,
            max_chunk_instances = 3,
        )
        @test_throws "the UMIs of a found module overflow UInt32" sum_and_compute_outlier_certificates!(
            context;
            cells_of_sharp_metacells = [[1, 2]],
            block_index_per_sharp_metacell = [1],
            sharp_metacell_indices = 1:1,
            UMIs_per_gene_per_cell = sparse(UInt32[2_500_000_000 0; 0 2_500_000_000]),
            total_UMIs_per_cell = UInt32[2_500_000_000, 2_500_000_000],
            min_outlier_fold = 0.5,
            min_foreign_outlier_fold = 1.0,
            outlier_UMIs_regularization = 1.0,
            outlier_min_significant_UMIs = 1,
        )
    end

    nested_test("compute_outlier_certificates with stored zeros") do
        # The first gene has a stored zero in three of the metacell's four cells. The certificates are those of the
        # same UMIs without the stored zeros.
        UMIs_with_stored_zeros =
            SparseMatrixCSC(2, 4, [1, 3, 5, 7, 9], [1, 2, 1, 2, 1, 2, 1, 2], UInt32[0, 3, 0, 4, 0, 5, 90, 2])
        certificates_per_UMIs =
            map((UMIs_with_stored_zeros, dropzeros(UMIs_with_stored_zeros))) do UMIs_per_gene_per_cell
                context = new_outlier_certificates_context(;
                    is_found_per_module_per_block = trues(1, 1),
                    module_index_per_gene_per_block = reshape([1, 0], 2, 1),
                    name_per_block = ["B1"],
                    name_per_module = ["M1"],
                    n_sharp_metacells = 1,
                    n_cells = 4,
                    n_genes = 2,
                    max_chunk_instances = 3,
                )
                sum_and_compute_outlier_certificates!(
                    context;
                    cells_of_sharp_metacells = [[1, 2, 3, 4]],
                    block_index_per_sharp_metacell = [1],
                    sharp_metacell_indices = 1:1,
                    UMIs_per_gene_per_cell,
                    total_UMIs_per_cell = UInt32[103, 104, 105, 192],
                    min_outlier_fold = 0.5,
                    min_foreign_outlier_fold = 1.0,
                    outlier_UMIs_regularization = 1.0,
                    outlier_min_significant_UMIs = 1,
                )
                return collect_outlier_certificates(
                    context;
                    cells_of_sharp_metacells = [[1, 2, 3, 4]],
                    is_modules_z_score_outlier_per_cell = falses(4),
                    n_cells = 4,
                )
            end
        with_stored_zeros, without_stored_zeros = certificates_per_UMIs
        @test with_stored_zeros.by_prev_module_name_per_cell[4] == "M1"
        for field_name in fieldnames(typeof(without_stored_zeros))
            @test getfield(with_stored_zeros, field_name) == getfield(without_stored_zeros, field_name)
        end
    end

    nested_test("compute_outlier_certificates after an overflow") do
        # The first metacell's module overflows. The second metacell, computed by the same context afterwards, gets the
        # certificates of a new context.
        UMIs_per_gene_per_cell = sparse(UInt32[
            2_500_000_000 0 50 0 0
            0 2_500_000_000 0 0 0
            0 0 50 100 100
        ])
        parameters = (;
            cells_of_sharp_metacells = [[1, 2], [3, 4, 5]],
            block_index_per_sharp_metacell = [1, 1],
            sharp_metacell_indices = [2],
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell = UInt32[2_500_000_000, 2_500_000_000, 100, 100, 100],
            min_outlier_fold = 0.5,
            min_foreign_outlier_fold = 1.0,
            outlier_UMIs_regularization = 1.0,
            outlier_min_significant_UMIs = 1,
        )

        function new_context()::OutlierCertificatesContext
            return new_outlier_certificates_context(;
                is_found_per_module_per_block = trues(1, 1),
                module_index_per_gene_per_block = reshape([1, 1, 0], 3, 1),
                name_per_block = ["B1"],
                name_per_module = ["M1"],
                n_sharp_metacells = 2,
                n_cells = 5,
                n_genes = 3,
                max_chunk_instances = 3,
            )
        end

        function second_certificates(context::OutlierCertificatesContext)::Any
            sum_and_compute_outlier_certificates!(context; parameters...)
            return collect_outlier_certificates(
                context;
                cells_of_sharp_metacells = parameters.cells_of_sharp_metacells,
                is_modules_z_score_outlier_per_cell = falses(5),
                n_cells = 5,
            )
        end

        reused_context = new_context()
        @test_throws "the UMIs of a found module overflow UInt32" sum_and_compute_outlier_certificates!(
            reused_context;
            parameters...,
            sharp_metacell_indices = [1],
        )
        reused_certificates = second_certificates(reused_context)
        new_certificates = second_certificates(new_context())
        @test new_certificates.by_prev_module_name_per_cell[3] == "M1"
        for field_name in fieldnames(typeof(new_certificates))
            @test getfield(reused_certificates, field_name)[3:5] == getfield(new_certificates, field_name)[3:5]
        end
    end

    nested_test("compute_block_indirection puts the cells without a prev block last") do
        # The block's cells 1 to 4 are in the prev blocks 2, none, 1 and 2. Each prev block's neighborhood is itself,
        # and its one series gene is its own pertinent marker.
        affected_prev_block_indices,
        gene_index_per_pertinent_marker,
        pertinent_marker_position_per_series_per_prev_block,
        block_runs = compute_block_indirection(;
            block_cell_indices = [1, 2, 3, 4],
            prev_block_index_per_cell = [2, 0, 1, 2],
            is_in_prev_neighborhood_per_other_prev_block_per_prev_block = Bool[1 0; 0 1],
            pertinent_neighborhood_marker_gene_indices_per_prev_block = [[1], [2]],
            is_prev_block_of_block = falses(2),
            is_affected_prev_block = falses(2),
            is_pertinent_marker_for_block = falses(2),
            pertinent_marker_position_per_gene = zeros(Int, 2),
        )
        @test affected_prev_block_indices == [1, 2]
        @test gene_index_per_pertinent_marker == [1, 2]
        @test pertinent_marker_position_per_series_per_prev_block == Dict(1 => [1], 2 => [2])
        @test block_runs.block_cell_position_per_row == [3, 1, 4, 2]
        @test block_runs.first_run_cell_per_run == [1, 2, 4]
        @test block_runs.run_indices_per_prev_block == Dict(1 => [1], 2 => [2])
    end

    nested_test("fill_walkable_block_fixed_values follows the rows") do
        # The block's cells 1, 2, 3 are in its rows 2, 3, 1. The walkable entries hold each row's entries, in the rows'
        # order: the cell of row 1 has 5 UMIs of marker 2, that of row 2 has 7 UMIs of marker 1, and that of row 3 has
        # none.
        block_runs = BlockRuns([3, 1, 2], [1, 4], Dict{Int, Vector{Int}}())
        total_UMIs_per_cell = UInt32[100, 200, 300]
        fixed_per_row_per_pertinent_marker = Matrix{Float32}(undef, 3, 2)
        fill_walkable_block_fixed_values!(
            fixed_per_row_per_pertinent_marker;
            block_cell_indices = UInt32[1, 2, 3],
            block_runs,
            first_entry_per_row = [1, 2, 3, 3],
            pertinent_marker_position_per_entry = UInt16[2, 1],
            UMIs_per_entry = UInt32[5, 7],
            total_UMIs_per_cell,
            n_pertinent_markers = 2,
            regularization = 1.0f-5,
        )
        @test fixed_per_row_per_pertinent_marker == Float32[
            regularized_log_fraction(0, 300, 1.0f-5) regularized_log_fraction(5, 300, 1.0f-5)
            regularized_log_fraction(7, 100, 1.0f-5) regularized_log_fraction(0, 100, 1.0f-5)
            regularized_log_fraction(0, 200, 1.0f-5) regularized_log_fraction(0, 200, 1.0f-5)
        ]
    end

    nested_test("populate_candidate_scratches of a marker past 32 bits") do
        # One K-candidate cluster holds both cells, whose UMIs of the one marker sum past `UInt32`.
        delta_context = DeltaCorrelationContext(;
            grouped_per_prev_block = GroupedSeriesCorrelations[],
            baseline_mean_correlation_per_prev_block = Float64[],
            group_index_per_block_per_prev_block = zeros(Int, 0, 0),
            total_UMIs_per_cell = UInt32[3_000_000_000, 3_000_000_000],
            gene_fraction_regularization = 1.0f-5,
            walkable_block_index = 1,
            block_cell_indices = UInt32[1, 2],
            affected_prev_block_indices = Int[],
            gene_index_per_pertinent_marker = [1],
            pertinent_marker_position_per_series_per_prev_block = Dict{Int, Vector{Int}}(),
            block_runs = BlockRuns([1, 2], [1], Dict{Int, Vector{Int}}()),
            fixed_per_row_per_pertinent_marker = fixed_values_view(Float32[], 1, 0, 0),
            total_UMIs_per_max_cluster = Vector{UInt64}(undef, 1),
            UMIs_per_pertinent_marker_per_max_cluster = Matrix{UInt32}(undef, 1, 1),
            variable_per_row_per_pertinent_marker = Matrix{Float32}(undef, 2, 1),
            is_active_per_row = Vector{Bool}(undef, 2),
            punctuated_total_per_row = Vector{Float32}(undef, 2),
            group_sums_scratch = GroupSumsScratch(1, 0),
        )
        @test_throws "in a K-candidate cluster overflow UInt32" populate_candidate_scratches!(
            SolutionCandidate(1, [2], [1.0], [1, 1]),
            2,
            delta_context,
            UInt16[1, 1],
            UInt32[3_000_000_000, 3_000_000_000],
            [1, 2, 3],
            delta_context.variable_per_row_per_pertinent_marker,
            delta_context.is_active_per_row,
        )
    end

    nested_test("ChunkedGeneInstances") do
        nested_test("()") do
            # Chunks of 3 instances, the last of 2. Gene 2 is in no instance.
            chunked_gene_instances =
                ChunkedGeneInstances([[1, 3, 4, 5], Int[], [2, 5]]; n_instances = 5, max_chunk_instances = 3)
            @test chunked_gene_instances.n_chunks == 2
            @test chunk_instances(chunked_gene_instances, 1) == 1:3
            @test chunk_instances(chunked_gene_instances, 2) == 4:5
            @test chunked_gene_instances.offset_in_chunk_per_entry == UInt16[0, 2, 0, 1, 1, 1]
            @test chunked_gene_instances.first_entry_per_chunk_per_gene == Int32[1 5 5; 3 5 6; 5 5 7]
        end

        nested_test("empty") do
            chunked_gene_instances = ChunkedGeneInstances([Int[]]; n_instances = 0)
            @test chunked_gene_instances.n_chunks == 1
            @test isempty(chunk_instances(chunked_gene_instances, 1))
        end
    end

    nested_test("walk_split splits a cluster appended by an accepted split") do
        # Points 1-40 are a wide blob B, made of two compact halves with different module UMIs. Points 41-80 are a
        # compact blob A. Splitting the single cluster appends B as cluster 2. That split is accepted, and K-means from
        # its centers doesn't improve it, so B must still be split, whatever the reject bits held before.
        rng = MersenneTwister(1)
        n_points = 80
        values_of_points = Matrix{Float32}(undef, 2, n_points)
        module_UMIs_per_found_module_per_block_cell = Matrix{UInt32}(undef, 2, n_points)
        for point_index in 1:n_points
            center, module_UMIs = if point_index <= 20
                (Float32[20, 0], UInt32[190, 10])
            elseif point_index <= 40
                (Float32[20, 3], UInt32[10, 190])
            else
                (Float32[0, 0], UInt32[100, 100])
            end
            values_of_points[:, point_index] .= center .+ 0.1f0 .* randn(rng, Float32, 2)
            module_UMIs_per_found_module_per_block_cell[:, point_index] .=
                module_UMIs .+ rand(rng, UInt32(0):UInt32(20), 2)
        end
        weight_per_point = fill(1000, n_points)
        max_k = 6
        dispersion_context = DispersionContext(;
            total_UMIs_per_cell = fill(UInt32(1000), n_points),
            block_cell_indices = collect(UInt32(1):UInt32(n_points)),
            module_UMIs_per_found_module_per_block_cell,
            is_found_per_module = trues(2),
            normalized_UMIs_quantile = 0.1f0,
            min_module_UMIs = 1,
            min_cells_dispersion = 0.0f0,
            max_cells_dispersion = 2.0f0,
            min_cluster_size = 5,
        )
        sizes_buffers = KmeansSizesBuffers{Float32}(; n_dims = 2, max_k, n_points)
        sizes_buffers.is_rejected_for_split_per_max_cluster .= true
        kmeans_buffer_pool = Channel{KMeansBuffers{Float32}}(1)
        put!(kmeans_buffer_pool, KMeansBuffers{Float32}(; n_dims = 2, max_k, n_points, pruning = true))
        dispersion_scratches_pool = Channel{DispersionScratches}(1)
        put!(dispersion_scratches_pool, DispersionScratches(; n_points, n_modules = 2))
        best_solution, current_solution, candidate_solution = [
            KmeansSolution{Float32}(;
                is_filled = false,
                n_dims = 2,
                n_points,
                k = 0,
                n_too_tight = 0,
                n_too_small = 0,
                n_too_wide = 0,
                n_too_large = 0,
                centers = Matrix{Float32}(undef, 2, max_k),
                assignments = Vector{Int}(undef, n_points),
                counts = Vector{Int}(undef, max_k),
                weight_per_cluster = Vector{Float64}(undef, max_k),
                cells_dispersion_per_cluster = Vector{Float32}(undef, max_k),
            ) for _ in 1:3
        ]
        perfect_candidates = SolutionCandidate[]
        rerun_kmeans!(
            best_solution,
            perfect_candidates,
            values_of_points,
            weight_per_point,
            nothing,
            1,
            5,
            50,
            1,
            2,
            kmeans_buffer_pool,
            dispersion_scratches_pool,
            dispersion_context,
            rng,
        )
        walk_split!(
            best_solution,
            current_solution,
            candidate_solution,
            perfect_candidates,
            values_of_points,
            weight_per_point,
            max_k,
            5,
            50,
            1,
            2,
            sizes_buffers,
            kmeans_buffer_pool,
            dispersion_scratches_pool,
            dispersion_context,
            rng,
        )
        @test penalty(best_solution) == (0, 0, 3)
    end
end
