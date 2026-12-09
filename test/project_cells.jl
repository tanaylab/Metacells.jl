import Metacells.AnalyzeModules.regularized_module_z_score
import Metacells.ProjectCells.DevianceThresholds
import Metacells.ProjectCells.ProjectionAtlas
import Metacells.ProjectCells.foreach_UMIs_per_module_per_metacell_of_block
import Metacells.ProjectCells.is_any_module_fold_deviant
import Metacells.ProjectCells.projected_metacell_of_query_cell
import Metacells.ProjectCells.sum_module_UMIs_per_metacell
import Metacells.SharpenMetacells.ChunkedGeneInstances
import Metacells.SharpenMetacells.outlier_fold

# Project a query cell with 50 UMIs in each of 2 module genes (100 in total) on an atlas of 2 blocks with 1 found module
# each. Metacells 1 and 2 are in block 1, and metacells 3 and 4 are in block 2. By default, in the modules z-scores of
# block 1, the distances of the metacells from the cell are 0, 1, 2 and 3. In those of block 2, they are 2, 3, 0 and 1.
# By default, all the metacells are in the neighborhood of each block. The walk starts at block 1. The distances of the
# cells of each metacell have a standard deviation of 1. By default, their mean is 0, so the z-scores are the distances.
# These are at most 3, below the maximal 4, so only the fold decides whether the cell is deviant.
function project_test_query_cell(
    module_UMIs_per_total_found_module_per_metacell::Matrix{UInt32};
    total_UMIs_per_metacell::Vector{UInt64} = fill(UInt64(1000), 4),
    own_metacell_index::Integer = 0,
    distance_per_metacell_per_block::Vector{Vector{Float32}} = [Float32[0, 1, 2, 3], Float32[2, 3, 0, 1]],
    indices_of_candidate_metacells_per_block::Vector{Vector{Int}} = [[1, 2, 3, 4], [1, 2, 3, 4]],
    mean_euclidean_modules_cells_distance_per_metacell::Vector{Float32} = zeros(Float32, 4),
)::Tuple{Int, Float32, Bool}
    z_score = regularized_module_z_score(UInt32(50), 100, 0.1f0, 0.1f0, 0.01f0)
    projection_atlas = ProjectionAtlas(
        Int32[0, 0],
        Matrix{Float32}(undef, 2, 0),
        zeros(2),
        Int32[1, 2],
        UInt16[1 0; 0 1],
        [1, 1],
        Float32[0.1 0.1],
        Float32[0.1 0.1],
        Float32[0.01, 0.01],
        indices_of_candidate_metacells_per_block,
        [
            reshape(z_score .+ distance_per_metacell[indices_of_candidate_metacells], 1, :) for
            (distance_per_metacell, indices_of_candidate_metacells) in
            zip(distance_per_metacell_per_block, indices_of_candidate_metacells_per_block)
        ],
        [1, 1, 2, 2],
        mean_euclidean_modules_cells_distance_per_metacell,
        ones(Float32, 4),
        UInt32[1, 2],
        module_UMIs_per_total_found_module_per_metacell,
        ChunkedGeneInstances([[1], [2]]; n_instances = 2, max_chunk_instances = 1),
        total_UMIs_per_metacell,
    )
    return projected_metacell_of_query_cell(
        projection_atlas,
        DevianceThresholds(exp2(2.0), exp2(3.0), 1.0, 40, 4.0);
        provisional_block_index = 1,
        query_gene_index_per_stored = [1, 2],
        UMIs_per_stored = UInt32[50, 50],
        total_UMIs = 100,
        own_metacell_index,
        own_modules_z_score = 0.0f0,
        actual_UMIs_per_chunk_instance = zeros(UInt32, 1),
        module_UMIs_per_found_module = Vector{UInt32}(undef, 1),
        z_score_per_found_module = Vector{Float32}(undef, 1),
        squared_distance_per_candidate_metacell = Vector{Float64}(undef, 4),
        visited_block_indices = Int[],
        is_visited_per_block = zeros(Bool, 2),
    )
end

# A metacell with 1000 UMIs, which the cell passes against, or is deviant for (it has no UMIs of the first module).
const PASSING_MODULE_UMIS = UInt32[500, 500]
const DEVIANT_MODULE_UMIS = UInt32[0, 500]

nested_test("project_cells") do
    nested_test("projected_metacell_of_query_cell") do
        nested_test("the nearest passes") do
            metacell_index, distance, is_deviant = project_test_query_cell(
                hcat(PASSING_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS),
            )
            @test metacell_index == 1
            @test distance ≈ 0 atol = 1e-3
            @test !is_deviant
        end

        nested_test("the second nearest passes") do
            metacell_index, distance, is_deviant = project_test_query_cell(
                hcat(DEVIANT_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS),
            )
            @test metacell_index == 2
            @test distance ≈ 1 atol = 1e-3
            @test !is_deviant
        end

        nested_test("the nearest has a large z-score") do
            metacell_index, distance, is_deviant = project_test_query_cell(
                hcat(PASSING_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS);
                mean_euclidean_modules_cells_distance_per_metacell = Float32[-10, 0, 0, 0],
            )
            @test metacell_index == 2
            @test distance ≈ 1 atol = 1e-3
            @test !is_deviant
        end

        nested_test("a visited block is ignored") do
            # Block 1 moves to block 2, whose nearest is in block 1, so it tests its own nearest.
            metacell_index, distance, is_deviant = project_test_query_cell(
                hcat(PASSING_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS);
                distance_per_metacell_per_block = [Float32[2, 3, 0, 1], Float32[0, 3, 1, 2]],
            )
            @test metacell_index == 3
            @test distance ≈ 1 atol = 1e-3
            @test !is_deviant
        end

        nested_test("moves to an unvisited block") do
            # The second nearest of block 1 is in block 2.
            metacell_index, distance, is_deviant = project_test_query_cell(
                hcat(DEVIANT_MODULE_UMIS, DEVIANT_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS);
                distance_per_metacell_per_block = [Float32[0, 2, 1, 3], Float32[2, 3, 0, 1]],
            )
            @test metacell_index == 3
            @test distance ≈ 0 atol = 1e-3
            @test !is_deviant
        end

        nested_test("two deviant metacells") do
            # The two nearest are deviant metacells of block 1, so the walk stops before the passing ones of block 2.
            metacell_index, distance, is_deviant = project_test_query_cell(
                hcat(DEVIANT_MODULE_UMIS, DEVIANT_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS),
            )
            @test metacell_index == 1
            @test distance ≈ 0 atol = 1e-3
            @test is_deviant
        end

        nested_test("none passes") do
            # The walk tests metacell 1 in block 1, and metacell 3 in block 2.
            metacell_index, distance, is_deviant = project_test_query_cell(
                hcat(DEVIANT_MODULE_UMIS, DEVIANT_MODULE_UMIS, DEVIANT_MODULE_UMIS, DEVIANT_MODULE_UMIS);
                distance_per_metacell_per_block = [Float32[0, 2, 1, 3], Float32[2, 3, 0, 1]],
            )
            @test metacell_index == 1
            @test distance ≈ 0 atol = 1e-3
            @test is_deviant
        end

        nested_test("no candidate is left") do
            # Block 1 moves to block 2, whose only candidate outside block 1 is metacell 3.
            metacell_index, distance, is_deviant = project_test_query_cell(
                hcat(DEVIANT_MODULE_UMIS, DEVIANT_MODULE_UMIS, DEVIANT_MODULE_UMIS, DEVIANT_MODULE_UMIS);
                distance_per_metacell_per_block = [Float32[2, 3, 0, 1], Float32[2, 3, 0, 1]],
                indices_of_candidate_metacells_per_block = [[1, 2, 3, 4], [1, 2, 3]],
            )
            @test metacell_index == 3
            @test distance ≈ 0 atol = 1e-3
            @test is_deviant
        end

        nested_test("own metacell") do
            # Metacell 1 is the cell and another cell with no module UMIs. The cell passes against it, unless it is
            # tested punctuated, where it expects no module UMIs.
            module_UMIs_per_total_found_module_per_metacell =
                hcat(UInt32[50, 50], PASSING_MODULE_UMIS, PASSING_MODULE_UMIS, PASSING_MODULE_UMIS)
            total_UMIs_per_metacell = UInt64[200, 1000, 1000, 1000]

            nested_test("other") do
                metacell_index, distance, is_deviant =
                    project_test_query_cell(module_UMIs_per_total_found_module_per_metacell; total_UMIs_per_metacell)
                @test metacell_index == 1
                @test !is_deviant
            end

            nested_test("punctuated") do
                metacell_index, distance, is_deviant = project_test_query_cell(
                    module_UMIs_per_total_found_module_per_metacell;
                    total_UMIs_per_metacell,
                    own_metacell_index = 1,
                )
                @test metacell_index == 2
                @test distance ≈ 1 atol = 1e-3
                @test !is_deviant
            end
        end
    end

    nested_test("is_any_module_fold_deviant") do
        rng = MersenneTwister(123)
        n_modules = 1000
        n_genes = 200
        min_outlier_fold = 2.0
        min_foreign_outlier_fold = 3.0
        outlier_UMIs_regularization = 1.0
        outlier_min_significant_UMIs = 40
        block_index_per_total_found_module = rand(rng, 1:5, n_modules)
        # Each gene is in up to 20 modules.
        total_found_module_indices_per_gene =
            Vector{Int32}[sort!(Int32.(randperm(rng, n_modules)[1:rand(rng, 0:20)])) for _ in 1:n_genes]
        n_deviant_cells = 0
        n_cells = 0
        for is_own in (false, true), trial in 1:200
            chunked_query_gene_instances = ChunkedGeneInstances(
                total_found_module_indices_per_gene;
                n_instances = n_modules,
                max_chunk_instances = (1, 3, 64, n_modules, 2 * n_modules)[mod1(trial, 5)],
            )
            scale = 0.001 + 0.01 * rand(rng)
            gene_index_per_stored = sort!(randperm(rng, n_genes)[1:rand(rng, 0:50)])
            UMIs_per_stored = UInt32.(rand(rng, 1:10, length(gene_index_per_stored)))
            actual_UMIs_per_total_found_module = zeros(UInt32, n_modules)
            for (gene_index, UMIs) in zip(gene_index_per_stored, UMIs_per_stored)
                actual_UMIs_per_total_found_module[total_found_module_indices_per_gene[gene_index]] .+= UMIs
            end
            if isodd(trial)
                module_UMIs_per_total_found_module = UInt32.(rand(rng, 0:20_000, n_modules))
            else
                # Close to the expected UMIs, so the cell isn't deviant.
                module_UMIs_per_total_found_module = UInt32.(round.(actual_UMIs_per_total_found_module ./ scale))
            end
            if is_own
                module_UMIs_per_total_found_module .+= actual_UMIs_per_total_found_module
            end
            metacell_block_index = rand(rng, 1:5)

            expected_is_deviant = false
            for total_found_module_index in 1:n_modules
                actual_UMIs = actual_UMIs_per_total_found_module[total_found_module_index]
                baseline_module_UMIs = Float64(module_UMIs_per_total_found_module[total_found_module_index])
                if is_own
                    baseline_module_UMIs -= actual_UMIs
                end
                expected_UMIs = baseline_module_UMIs * scale
                min_fold = if block_index_per_total_found_module[total_found_module_index] == metacell_block_index
                    min_outlier_fold
                else
                    min_foreign_outlier_fold
                end
                expected_is_deviant |=
                    actual_UMIs + expected_UMIs >= outlier_min_significant_UMIs &&
                    outlier_fold(; actual_UMIs, expected_UMIs, outlier_UMIs_regularization) > min_fold
            end

            actual_UMIs_per_chunk_instance = zeros(UInt32, chunked_query_gene_instances.n_chunk_instances)
            @test is_any_module_fold_deviant(;
                query_gene_index_per_stored = gene_index_per_stored,
                UMIs_per_stored,
                chunked_query_gene_instances,
                actual_UMIs_per_chunk_instance,
                module_UMIs_per_total_found_module,
                block_index_per_total_found_module,
                metacell_block_index,
                is_own,
                scale,
                native_min_fold_ratio = exp2(min_outlier_fold),
                foreign_min_fold_ratio = exp2(min_foreign_outlier_fold),
                outlier_UMIs_regularization,
                outlier_min_significant_UMIs,
            ) == expected_is_deviant
            @test all(iszero, actual_UMIs_per_chunk_instance)
            n_deviant_cells += expected_is_deviant
            n_cells += 1
        end
        @test 0 < n_deviant_cells < n_cells
    end

    nested_test("compute_tensor_of_UMIs_per_block_per_module_per_metacell!") do
        UMIs_per_gene_per_metacell = UInt32[
            1 0 2 0
            3 0 0 1
            0 0 5 2
            4 1 0 0
            0 0 0 6
            2 0 3 0
        ]
        # B1 finds X (G1, G2) and Y (G3), whose sums include zeros; B2 finds nothing; B3 finds Y (G6) and Z (G1, G2).
        module_per_gene_per_block = [
            "X" "" "Z"
            "X" "" "Z"
            "Y" "" ""
            "Z" "" ""
            "" "X" "X"
            "" "" "Y"
        ]
        is_found_per_module_per_block = [
            true false false
            true false true
            false false true
        ]
        expected_UMIs_per_module_per_metacell_per_block =
            [UInt32[4 0 2 1; 0 0 5 2; 0 0 0 0], zeros(UInt32, 3, 4), UInt32[0 0 0 0; 2 0 3 0; 4 0 2 1]]

        nested_test("computation") do
            for UMIs in (UMIs_per_gene_per_metacell, sparse(UMIs_per_gene_per_metacell))
                daf = MemoryDaf(; name = "tensor!")
                add_axis!(daf, "gene", ["G$(gene_index)" for gene_index in 1:6])
                add_axis!(daf, "metacell", ["M$(metacell_index)" for metacell_index in 1:4])
                add_axis!(daf, "module", ["X", "Y", "Z"])
                add_axis!(daf, "block", ["B1", "B2", "B3"])
                set_matrix!(daf, "gene", "metacell", "UMIs", UMIs)
                set_matrix!(daf, "gene", "block", "module", module_per_gene_per_block)
                set_matrix!(daf, "module", "block", "is_found", is_found_per_module_per_block)
                compute_tensor_of_UMIs_per_block_per_module_per_metacell!(daf)
                for (block_name, expected_UMIs_per_module_per_metacell) in
                    zip(["B1", "B2", "B3"], expected_UMIs_per_module_per_metacell_per_block)
                    @test get_matrix(daf, "module", "metacell", "$(block_name)_UMIs").array ==
                          expected_UMIs_per_module_per_metacell
                end
            end
        end

        nested_test("batches") do
            for max_batch_found_modules in 1:3
                written_block_indices = Int[]
                foreach_UMIs_per_module_per_metacell_of_block(;
                    UMIs_per_metacell_per_gene = permutedims(UMIs_per_gene_per_metacell),
                    is_found_per_module_per_block,
                    gene_indices_per_total_found_module = [[1, 2], [3], [6], [1, 2]],
                    max_batch_found_modules,
                ) do block_index, UMIs_per_module_per_metacell
                    expected_UMIs_per_module_per_metacell = expected_UMIs_per_module_per_metacell_per_block[block_index]
                    @test UMIs_per_module_per_metacell == expected_UMIs_per_module_per_metacell
                    @test nnz(UMIs_per_module_per_metacell) == count(!iszero, expected_UMIs_per_module_per_metacell)
                    push!(written_block_indices, block_index)
                    return nothing
                end
                @test written_block_indices == [1, 2, 3]
            end
        end
    end

    nested_test("sum_module_UMIs_per_metacell") do
        UMIs_per_atlas_gene_per_metacell = UInt32[
            1 0
            2 4
            5 3
        ]
        gene_indices_per_total_found_module = [[1, 2], [3], [1, 3]]
        expected_module_UMIs_per_total_found_module_per_metacell = UInt32[
            3 4
            5 3
            6 3
        ]

        nested_test("dense") do
            @test sum_module_UMIs_per_metacell(;
                UMIs_per_atlas_gene_per_metacell,
                gene_indices_per_total_found_module,
            ) == expected_module_UMIs_per_total_found_module_per_metacell
        end

        nested_test("sparse") do
            @test sum_module_UMIs_per_metacell(;
                UMIs_per_atlas_gene_per_metacell = sparse(UMIs_per_atlas_gene_per_metacell),
                gene_indices_per_total_found_module,
            ) == expected_module_UMIs_per_total_found_module_per_metacell
        end

        nested_test("overflow") do
            @test_throws AssertionError sum_module_UMIs_per_metacell(;
                UMIs_per_atlas_gene_per_metacell = reshape(UInt32[3_000_000_000, 3_000_000_000], 2, 1),
                gene_indices_per_total_found_module = [[1, 2]],
            )
        end
    end
end
