import Metacells.ComputeModules.closest_column_position
import Metacells.ComputeModules.fill_is_selected_per_gene!
import Metacells.ComputeModules.fill_z_score_per_metacell_per_gene!

nested_test("compute_modules") do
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
