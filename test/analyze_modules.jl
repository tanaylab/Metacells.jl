import Metacells.AnalyzeModules.compute_punctuated_distance_z_score_per_point!
import Metacells.AnalyzeModules.compute_stats_of_linear_fraction_in_region_cells_per_module_per_block
import Metacells.AnalyzeModules.compute_module_UMIs_per_found_module_per_block_cell_per_block
import Metacells.AnalyzeModules.compute_z_score_and_module_UMIs_per_found_module_per_block_cell_per_block
import Metacells.AnalyzeModules.FoundModules
import Metacells.AnalyzeModules.FoundModulesScoring
import Metacells.AnalyzeModules.regularized_module_z_score
import Metacells.AnalyzeModules.PunctuatedDistanceBuffers
import Metacells.AnalyzeModules.sparse_mean_cells_z_score_per_metacell_per_module

# The punctuated z score by its definition, in `Float64`: each point's distance from the center of the other points,
# against the mean and standard deviation of the other points' distances from that center.
function expected_punctuated_z_score_per_point(value_per_dim_per_point::AbstractMatrix)::Vector{Float64}
    values = Float64.(value_per_dim_per_point)
    n_points = size(values, 2)
    z_score_per_point = zeros(n_points)
    for point_index in 1:n_points
        other_indices = [index for index in 1:n_points if index != point_index]
        center = vec(sum(values[:, other_indices]; dims = 2)) ./ length(other_indices)
        own_distance = sqrt(sum((values[:, point_index] .- center) .^ 2))
        other_distances = [sqrt(sum((values[:, index] .- center) .^ 2)) for index in other_indices]
        mean_distance = sum(other_distances) / length(other_distances)
        variance = sum((other_distances .- mean_distance) .^ 2) / (length(other_distances) - 1)
        z_score_per_point[point_index] = (own_distance - mean_distance) / sqrt(variance)
    end
    return z_score_per_point
end

# The squared distance of each point from the center of all the points, in `Float64`.
function expected_squared_distance_per_point(value_per_dim_per_point::AbstractMatrix)::Vector{Float64}
    values = Float64.(value_per_dim_per_point)
    center = vec(sum(values; dims = 2)) ./ size(values, 2)
    return vec(sum((values .- center) .^ 2; dims = 1))
end

# Test `compute_stats_of_linear_fraction_in_region_cells_per_module_per_block` against the mean and standard deviation
# of the module fractions of each block's region cells, in `Float64`. The modules are named `M1` and `M2`.
function test_stats_of_linear_fraction_in_region_cells(;
    UMIs_per_gene_per_cell::AbstractMatrix{<:Unsigned},
    module_per_gene_per_block::AbstractMatrix{<:AbstractString},
    group_index_per_cell::AbstractVector{<:Integer},
    is_in_region_per_group_per_block::AbstractMatrix{Bool},
)::Nothing
    n_genes, n_cells = size(UMIs_per_gene_per_cell)
    n_blocks = size(module_per_gene_per_block, 2)
    module_names = ["M1", "M2"]
    daf = MemoryDaf(; name = "stats!")
    add_axis!(daf, "gene", ["G$(gene_index)" for gene_index in 1:n_genes])
    add_axis!(daf, "cell", ["C$(cell_index)" for cell_index in 1:n_cells])
    add_axis!(daf, "block", ["B$(block_index)" for block_index in 1:n_blocks])
    add_axis!(daf, "module", module_names)
    set_matrix!(daf, "gene", "block", "module", module_per_gene_per_block)
    set_matrix!(daf, "module", "block", "is_found", trues(2, n_blocks))
    set_matrix!(daf, "gene", "cell", "UMIs", sparse(UMIs_per_gene_per_cell))
    total_UMIs_per_cell = UInt32.(vec(sum(UMIs_per_gene_per_cell; dims = 1))) .+ UInt32(3)
    set_vector!(daf, "cell", "total_UMIs", total_UMIs_per_cell)
    mean_per_module_per_block, std_per_module_per_block =
        compute_stats_of_linear_fraction_in_region_cells_per_module_per_block(
            daf;
            group_index_per_cell,
            is_in_region_per_group_per_block,
            loop_name = "stats",
        )
    for block_index in 1:n_blocks
        region_cells = [
            cell_index for cell_index in 1:n_cells if group_index_per_cell[cell_index] > 0 &&
                is_in_region_per_group_per_block[group_index_per_cell[cell_index], block_index]
        ]
        for (module_index, module_name) in enumerate(module_names)
            module_genes = findall(module_per_gene_per_block[:, block_index] .== module_name)
            fractions = [
                sum(Float64.(UMIs_per_gene_per_cell[module_genes, cell_index])) / total_UMIs_per_cell[cell_index]
                for cell_index in region_cells
            ]
            @test isapprox(mean_per_module_per_block[module_index, block_index], mean(fractions))
            @test isapprox(std_per_module_per_block[module_index, block_index], std(fractions))
        end
    end
    return nothing
end

nested_test("analyze_modules") do
    nested_test("compute_stats_of_linear_fraction_in_region_cells_per_module_per_block") do
        nested_test("few cells") do
            # In B1, G1 and G2 are M1 and G3 is M2. In B2, G2 and G3 are M1 and G1 is M2. G4 is in no module.
            # Cell 3 is in no group. B1's region is the first group, B2's is both.
            test_stats_of_linear_fraction_in_region_cells(;
                UMIs_per_gene_per_cell = UInt32[
                    1 0 2 5 0 3
                    4 1 0 0 2 2
                    0 3 1 2 6 0
                    2 2 2 1 1 1
                ],
                module_per_gene_per_block = ["M1" "M2"; "M1" "M1"; "M2" "M1"; "" ""],
                group_index_per_cell = [1, 1, 0, 2, 2, 2],
                is_in_region_per_group_per_block = Bool[1 1; 0 1],
            )
            return nothing
        end

        # Every 4th cell is in no group. The other 33 cells make 17 leaves of the reduction, more than are reduced
        # at once (up to 16 threads).
        nested_test("many cells") do
            # In B1, G1 to G16 are M1 and G17 to G28 are M2. In B2, G9 to G24 are M2 and G25 to G40 are M1.
            n_genes = 40
            n_cells = 44
            module_names_per_block = [["M1", "M2", ""], ["", "M2", "M1"]]
            last_genes_per_block = [[16, 28, n_genes], [8, 24, n_genes]]
            test_stats_of_linear_fraction_in_region_cells(;
                UMIs_per_gene_per_cell = UInt32[
                    1 + (gene_index * 7 + cell_index * 3) % 11 for gene_index in 1:n_genes, cell_index in 1:n_cells
                ],
                module_per_gene_per_block = [
                    module_names_per_block[block_index][findfirst(
                        last_gene -> gene_index <= last_gene,
                        last_genes_per_block[block_index],
                    )] for gene_index in 1:n_genes, block_index in 1:2
                ],
                group_index_per_cell = [cell_index % 4 for cell_index in 1:n_cells],
                is_in_region_per_group_per_block = Bool[1 0; 1 1; 0 1],
            )
            return nothing
        end
    end

    nested_test("compute_matrix_of_cells_dispersion_per_metacell_per_module") do
        daf = MemoryDaf(; name = "dispersion!")
        add_axis!(daf, "gene", ["G1", "G2", "G3", "G4"])
        add_axis!(daf, "cell", ["C$(cell_index)" for cell_index in 1:8])
        add_axis!(daf, "block", ["B1", "B2"])
        add_axis!(daf, "metacell", ["M1", "M2", "M3"])
        add_axis!(daf, "module", ["X", "Y"])
        # M1 and M3 are in B1, and M2 is in B2. M3 has a single cell.
        metacell_index_per_cell = [1, 1, 1, 1, 2, 2, 2, 3]
        set_vector!(daf, "cell", "metacell", ["M$(metacell_index)" for metacell_index in metacell_index_per_cell])
        block_index_per_metacell = [1, 2, 1]
        set_vector!(daf, "metacell", "block", ["B$(block_index)" for block_index in block_index_per_metacell])
        set_vector!(daf, "metacell", "n_cells", [4, 3, 1])
        # In B1, G1 and G2 are X and G3 is Y. In B2, G2 and G4 are X, and Y isn't found.
        set_matrix!(daf, "gene", "block", "module", ["X" ""; "X" "X"; "Y" ""; "" "X"])
        is_found_per_module_per_block = Bool[1 1; 1 0]
        set_matrix!(daf, "module", "block", "is_found", is_found_per_module_per_block)
        UMIs_per_gene_per_cell = UInt32[
            10 4 7 12 3 9 6 5
            3 8 6 2 1 2 1 2
            1 0 2 1 0 3 1 4
            5 6 4 7 2 1 3 3
        ]
        set_matrix!(daf, "gene", "cell", "UMIs", sparse(UMIs_per_gene_per_cell))
        total_UMIs_per_cell = UInt32.(vec(sum(UMIs_per_gene_per_cell; dims = 1))) .+ UInt32(5)
        set_vector!(daf, "cell", "total_UMIs", total_UMIs_per_cell)
        compute_matrix_of_cells_dispersion_per_metacell_per_module!(daf)
        cells_dispersion_per_module_per_metacell = get_matrix(daf, "module", "metacell", "cells_dispersion")
        # M1's Y is below the threshold of 9. M2's X is the only module found in B2, and its mean is below 9, so the
        # threshold drops to its mean, rounded down.
        module_genes_per_module_per_block = [[[1, 2], [3]], [[2, 4], Int[]]]
        for metacell_index in 1:3
            cell_indices = findall(==(metacell_index), metacell_index_per_cell)
            if length(cell_indices) < 2
                @test all(cells_dispersion_per_module_per_metacell[:, metacell_index] .== 0)
                continue
            end
            block_index = block_index_per_metacell[metacell_index]
            normalized_total_UMIs = quantile(Float64.(total_UMIs_per_cell[cell_indices]), 0.25)
            mean_per_module = zeros(2)
            dispersion_per_module = zeros(2)
            for module_index in 1:2
                if is_found_per_module_per_block[module_index, block_index]
                    module_genes = module_genes_per_module_per_block[block_index][module_index]
                    normalized_module_UMIs = [
                        sum(Float64.(UMIs_per_gene_per_cell[module_genes, cell_index])) * normalized_total_UMIs /
                        total_UMIs_per_cell[cell_index] for cell_index in cell_indices
                    ]
                    mean_per_module[module_index] = mean(normalized_module_UMIs)
                    dispersion_per_module[module_index] =
                        std(normalized_module_UMIs) / sqrt(mean_per_module[module_index])
                end
            end
            threshold = min(9, floor(maximum(mean_per_module)))
            for module_index in 1:2
                expected_dispersion =
                    mean_per_module[module_index] >= threshold ? dispersion_per_module[module_index] : 0
                @test isapprox(
                    cells_dispersion_per_module_per_metacell[module_index, metacell_index],
                    expected_dispersion,
                )
            end
        end

        # The same UMIs stored dense are an error naming the matrix.
        set_matrix!(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell; overwrite = true)
        @test_throws chomp("""
                     the matrix: UMIs
                     for the rows axis: gene
                     for the columns axis: cell
                     is not sparse
                     in the daf data: dispersion!
                     """) compute_matrix_of_cells_dispersion_per_metacell_per_module!(daf; overwrite = true)
    end

    # The sweep of the cells of each block gives each cell the z-scores and the UMIs of its block's found modules.
    # `UInt8` block indices give the same, for cells from index 128 up as well.
    nested_test("sweep_found_modules_of_block_cells") do
        rng = MersenneTwister(123)
        n_cells = 250
        n_blocks = 2
        UMIs_per_gene_per_cell = sparse(UInt32.(rand(rng, 0:5, 6, n_cells)))
        total_UMIs_per_cell = UInt32.(vec(sum(UMIs_per_gene_per_cell; dims = 1))) .+ UInt32(10)
        # Every third cell has no block.
        block_index_per_cell = [cell_index % 3 == 0 ? 0 : 1 + cell_index % 2 for cell_index in 1:n_cells]
        # Of the three modules, the second isn't found in the first block. The fifth gene is in no module.
        is_found_per_module_per_block = Bool[1 1; 0 1; 1 1]
        module_index_per_gene_per_block = UInt8[1 1; 1 2; 3 2; 3 3; 0 0; 2 1]
        mean_linear_fraction_in_environment_cells_per_module_per_block = Float32[0.3 0.2; 0.5 0.4; 0.2 0.1]
        std_linear_fraction_in_environment_cells_per_module_per_block = Float32[0.1 0.2; 0.2 0.1; 0.05 0.3]
        std_fraction_regularization_per_block = Float32[0.01, 0.02]
        scoring = FoundModulesScoring(;
            is_found_per_module_per_block,
            module_index_per_gene_per_block,
            mean_linear_fraction_in_environment_cells_per_module_per_block,
            std_linear_fraction_in_environment_cells_per_module_per_block,
            std_fraction_regularization_per_block,
        )
        block_cell_indices_per_block = [findall(block_index_per_cell .== block_index) for block_index in 1:n_blocks]

        results_per_index_type = map((block_index_per_cell, UInt8.(block_index_per_cell))) do block_index_per_cell
            return compute_z_score_and_module_UMIs_per_found_module_per_block_cell_per_block(;
                scoring,
                block_index_per_cell,
                block_cell_indices_per_block,
                UMIs_per_gene_per_cell,
                total_UMIs_per_cell,
            )
        end
        @test results_per_index_type[2] == results_per_index_type[1]

        block_position_per_cell,
        z_score_per_found_module_per_block_cell_per_block,
        module_UMIs_per_found_module_per_block_cell_per_block = results_per_index_type[1]
        for block_index in 1:n_blocks
            found_module_indices = findall(is_found_per_module_per_block[:, block_index])
            for (block_cell_position, cell_index) in enumerate(block_cell_indices_per_block[block_index])
                @test block_position_per_cell[cell_index] == block_cell_position
                for (found_position, module_index) in enumerate(found_module_indices)
                    module_UMIs = sum(
                        UMIs_per_gene_per_cell[gene_index, cell_index] for gene_index in 1:6 if
                        module_index_per_gene_per_block[gene_index, block_index] == module_index
                    )
                    @test module_UMIs_per_found_module_per_block_cell_per_block[block_index][
                        found_position,
                        block_cell_position,
                    ] == module_UMIs
                    @test z_score_per_found_module_per_block_cell_per_block[block_index][
                        found_position,
                        block_cell_position,
                    ] == Float32(
                        regularized_module_z_score(
                            module_UMIs,
                            total_UMIs_per_cell[cell_index],
                            mean_linear_fraction_in_environment_cells_per_module_per_block[module_index, block_index],
                            std_linear_fraction_in_environment_cells_per_module_per_block[module_index, block_index],
                            std_fraction_regularization_per_block[block_index],
                        ),
                    )
                end
            end
        end
        @test all(block_position_per_cell[block_index_per_cell .== 0] .== 0)

        # Summing the module UMIs alone gives the same UMIs.
        @test compute_module_UMIs_per_found_module_per_block_cell_per_block(;
            found_modules = FoundModules(; is_found_per_module_per_block, module_index_per_gene_per_block),
            block_index_per_cell,
            block_cell_indices_per_block,
            UMIs_per_gene_per_cell,
        ) == (block_position_per_cell, module_UMIs_per_found_module_per_block_cell_per_block)

        # The found position of each gene in each block, of the smallest unsigned type that holds them.
        found_modules = FoundModules(; is_found_per_module_per_block, module_index_per_gene_per_block)
        found_position_per_gene_per_block = found_modules.found_position_per_gene_per_block
        @test eltype(found_position_per_gene_per_block) == UInt8
        @test found_position_per_gene_per_block == [1 1; 1 2; 2 2; 2 3; 0 0; 0 1]
        for (n_modules, found_position_type) in ((256, UInt16), (65_536, UInt32))
            found_position_per_gene_per_block = FoundModules(;
                is_found_per_module_per_block = fill(true, n_modules, 1),
                module_index_per_gene_per_block = reshape(collect(n_modules:-1:1), n_modules, 1),
            ).found_position_per_gene_per_block
            @test eltype(found_position_per_gene_per_block) == found_position_type
            @test vec(found_position_per_gene_per_block) == n_modules:-1:1
        end
    end

    nested_test("compute_punctuated_distance_z_score_per_point") do
        buffers = PunctuatedDistanceBuffers(; max_n_dims = 5, max_n_points = 150)

        nested_test("sums in float64") do
            # Points near 1000: in `Float32`, the rounding of their center shifts every distance. More points than a
            # panel of the Gram matrix, taken from the columns in reverse order.
            rng = MersenneTwister(123)
            value_per_dim_per_column = Float32.(1000 .+ 0.01 .* randn(rng, 5, 200))
            column_per_point = collect(200:-1:51)
            z_score_per_point = Vector{Float32}(undef, 150)
            squared_distance_per_point = compute_punctuated_distance_z_score_per_point!(
                z_score_per_point,
                value_per_dim_per_column,
                column_per_point;
                buffers,
            )
            value_per_dim_per_point = value_per_dim_per_column[:, column_per_point]
            @test maximum(abs.(z_score_per_point .- expected_punctuated_z_score_per_point(value_per_dim_per_point))) <
                  1e-4
            @test maximum(
                abs.(squared_distance_per_point .- expected_squared_distance_per_point(value_per_dim_per_point)),
            ) < 1e-9
        end

        nested_test("three points") do
            # Each point's two other points are at the same distance from their own center, so a metacell has at least 4
            # cells.
            value_per_dim_per_column = Float32[0 3 7; 0 4 1]
            z_score_per_point = Vector{Float32}(undef, 3)
            @test_throws AssertionError compute_punctuated_distance_z_score_per_point!(
                z_score_per_point,
                value_per_dim_per_column,
                1:3;
                buffers,
            )
        end

        nested_test("identical other points") do
            # The last point's other points are identical, so their distances from their center are all zero. Their
            # variance is floored at its rounding error, so the last point, which is away from them, is far from them.
            value_per_dim_per_column = Float32[1 1 1 1 1 2; 1 1 1 1 1 3]
            z_score_per_point = Vector{Float32}(undef, 6)
            compute_punctuated_distance_z_score_per_point!(z_score_per_point, value_per_dim_per_column, 1:6; buffers)
            expected_z_score_per_point = expected_punctuated_z_score_per_point(value_per_dim_per_column)
            @test maximum(abs.(z_score_per_point[1:5] .- expected_z_score_per_point[1:5])) < 1e-4
            @test 1e5 < z_score_per_point[6] < floatmax(Float32)
        end

        nested_test("identical points") do
            value_per_dim_per_column = Float32[1 1 1 1 1; 2 2 2 2 2]
            z_score_per_point = Vector{Float32}(undef, 5)
            compute_punctuated_distance_z_score_per_point!(z_score_per_point, value_per_dim_per_column, 1:5; buffers)
            @test z_score_per_point == [0, 0, 0, 0, 0]
        end
    end

    nested_test("sparse_mean_cells_z_score_per_metacell_per_module") do
        # Found modules 2 and 4 (of 5), in region metacells 3, 5 and 6 (of 7); one mean is zero.
        mean_cells_z_score_per_metacell_per_module = sparse_mean_cells_z_score_per_metacell_per_module(;
            mean_cells_z_score_per_found_module_per_region_metacell = Float32[
                1.5 0 -2
                0.5 3 1
            ],
            metacell_index_per_region_metacell = [3, 5, 6],
            module_index_per_found_module = [2, 4],
            n_metacells = 7,
            n_modules = 5,
        )
        @test mean_cells_z_score_per_metacell_per_module isa SparseMatrixCSC{Float32, UInt16}
        @test nnz(mean_cells_z_score_per_metacell_per_module) == 5
        expected_mean_cells_z_score_per_metacell_per_module = zeros(Float32, 7, 5)
        expected_mean_cells_z_score_per_metacell_per_module[[3, 6], 2] .= [1.5, -2]
        expected_mean_cells_z_score_per_metacell_per_module[[3, 5, 6], 4] .= [0.5, 3, 1]
        @test mean_cells_z_score_per_metacell_per_module == expected_mean_cells_z_score_per_metacell_per_module
    end
end
