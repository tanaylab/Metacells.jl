import Metacells.ComputeBlocks.compute_confidence_intervals

nested_test("compute_blocks") do
    nested_test("blocks leave the skeleton fractions query unchanged") do
        for n_blocks in (nothing, 2)
            nested_test("$(n_blocks === nothing ? "hclust" : "n_blocks")") do
                daf = dense_skeleton_fractions_daf()
                linear_fraction_per_skeleton_per_metacell = Matrix(get_query(daf, SKELETON_FRACTIONS_QUERY).array)
                compute_metacells_blocks!(daf; n_blocks, rng = MersenneTwister(123), overwrite = true)
                @test get_query(daf, SKELETON_FRACTIONS_QUERY).array == linear_fraction_per_skeleton_per_metacell
            end
        end
    end

    nested_test("compute_confidence_intervals with totals past 32 bits") do
        linear_fraction_per_skeleton_per_metacell = Float32[0.25 0.5; 0.001 0.0]
        total_UMIs_per_metacell = UInt64[6_000_000_000, 1_000]
        gene_fraction_regularization = 1.0f-5
        fold_confidence = 0.9
        min_confidence_UMIs = 3
        confidence_intervals = compute_confidence_intervals(;
            linear_fraction_per_skeleton_per_metacell,
            total_UMIs_per_metacell,
            gene_fraction_regularization,
            fold_confidence,
            min_confidence_UMIs,
        )
        confidence_stds = 1.2815515655446004  # The 0.9 quantile of the standard normal distribution.
        for metacell_index in 1:2, skeleton_index in 1:2
            fraction = Float64(linear_fraction_per_skeleton_per_metacell[skeleton_index, metacell_index])
            total = Float64(total_UMIs_per_metacell[metacell_index])
            confidence = confidence_stds * max(sqrt(fraction * total), min_confidence_UMIs) / total
            @test isapprox(
                confidence_intervals.low_log_linear_fraction_per_skeleton_per_metacell[skeleton_index, metacell_index],
                log2(max(fraction - confidence, 0.0) + gene_fraction_regularization);
                rtol = 1e-6,
            )
            @test isapprox(
                confidence_intervals.high_log_linear_fraction_per_skeleton_per_metacell[skeleton_index, metacell_index],
                log2(fraction + confidence + gene_fraction_regularization);
                rtol = 1e-6,
            )
        end
    end
end
