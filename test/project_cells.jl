import Metacells.ProjectCells.is_any_module_fold_deviant
import Metacells.ProjectCells.sum_module_UMIs_per_projected_metacell
import Metacells.SharpenMetacells.outlier_fold

nested_test("project_cells") do
    nested_test("is_any_module_fold_deviant") do
        rng = MersenneTwister(123)
        n_modules = 1000
        min_outlier_fold = 2.0
        min_foreign_outlier_fold = 3.0
        outlier_UMIs_regularization = 1.0
        outlier_min_significant_UMIs = 40
        block_index_per_total_found_module = rand(rng, 1:5, n_modules)
        n_deviant_cells = 0
        n_cells = 0
        for is_own in (false, true), trial in 1:200
            scale = 0.001 + 0.01 * rand(rng)
            module_UMIs_per_total_found_module = UInt32.(rand(rng, 0:20_000, n_modules))
            if isodd(trial)
                actual_UMIs_per_total_found_module = UInt32.(rand(rng, 0:60, n_modules))
            else
                # Close to the expected UMIs, so the cell isn't deviant.
                actual_UMIs_per_total_found_module = UInt32.(round.(module_UMIs_per_total_found_module .* scale))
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

            @test is_any_module_fold_deviant(;
                actual_UMIs_per_total_found_module,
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
            n_deviant_cells += expected_is_deviant
            n_cells += 1
        end
        @test 0 < n_deviant_cells < n_cells
    end

    nested_test("sum_module_UMIs_per_projected_metacell sums past 32 bits") do
        UMIs_per_atlas_gene_per_metacell = UInt32[3_000_000_000 1; 3_000_000_000 2; 5 3]
        module_UMIs_per_total_found_module_per_metacell = sum_module_UMIs_per_projected_metacell(;
            UMIs_per_atlas_gene_per_metacell,
            gene_indices_per_total_found_module = [[1, 2], [3]],
            is_projected_per_metacell = [true, false],
        )
        @test module_UMIs_per_total_found_module_per_metacell == [6_000_000_000 0; 5 0]
    end
end
