function correlations_daf(; is_sparse::Bool)::MemoryDaf
    rng = MersenneTwister(123456)
    n_genes = 20
    n_metacells = 4
    n_cells = 40

    daf = MemoryDaf(; name = "correlations!")
    add_axis!(daf, "gene", ["G$(gene_index)" for gene_index in 1:n_genes])
    add_axis!(daf, "metacell", ["M$(metacell_index)" for metacell_index in 1:n_metacells])
    add_axis!(daf, "cell", ["C$(cell_index)" for cell_index in 1:n_cells])

    set_vector!(daf, "gene", "is_marker", Bool[gene_index % 3 != 0 for gene_index in 1:n_genes])
    set_vector!(daf, "gene", "is_lateral", Bool[gene_index == 2 for gene_index in 1:n_genes])

    # The last cell is in no metacell.
    metacell_index_per_cell = Int[(cell_index - 1) % n_metacells + 1 for cell_index in 1:n_cells]
    metacell_index_per_cell[n_cells] = 0
    set_vector!(daf, "cell", "metacell", metacell_names(metacell_index_per_cell))

    # Every seventh cell is projected onto the next metacell. The fifth cell isn't projected. The last cell is projected
    # onto the first metacell.
    projected_metacell_index_per_cell = copy(metacell_index_per_cell)
    for cell_index in 1:7:n_cells
        projected_metacell_index_per_cell[cell_index] = mod1(metacell_index_per_cell[cell_index] + 1, n_metacells)
    end
    projected_metacell_index_per_cell[5] = 0
    projected_metacell_index_per_cell[n_cells] = 1
    set_vector!(daf, "cell", "projected_metacell", metacell_names(projected_metacell_index_per_cell))

    # The fourth gene is only in the last cell, so it is in no metacell. The fifth gene is only in the fifth cell, so it
    # is in no projected cell.
    UMIs_per_cell_per_gene = UInt32.(rand(rng, 0:30, n_cells, n_genes) .* (rand(rng, n_cells, n_genes) .< 0.7))
    UMIs_per_cell_per_gene[:, 4:5] .= 0
    UMIs_per_cell_per_gene[n_cells, 4] = 7
    UMIs_per_cell_per_gene[5, 5] = 7
    set_matrix!(daf, "cell", "gene", "UMIs", sparse(UMIs_per_cell_per_gene))
    total_UMIs_per_cell = UInt32.(vec(sum(UMIs_per_cell_per_gene; dims = 2))) .+ UInt32(10)
    set_vector!(daf, "cell", "total_UMIs", total_UMIs_per_cell)

    UMIs_per_metacell_per_gene = zeros(UInt32, n_metacells, n_genes)
    total_UMIs_per_metacell = zeros(UInt32, n_metacells)
    for cell_index in 1:n_cells
        metacell_index = metacell_index_per_cell[cell_index]
        if metacell_index > 0
            UMIs_per_metacell_per_gene[metacell_index, :] .+= UMIs_per_cell_per_gene[cell_index, :]
            total_UMIs_per_metacell[metacell_index] += total_UMIs_per_cell[cell_index]
        end
    end
    set_matrix!(
        daf,
        "metacell",
        "gene",
        "UMIs",
        is_sparse ? sparse(UMIs_per_metacell_per_gene) : UMIs_per_metacell_per_gene,
    )
    set_vector!(daf, "metacell", "total_UMIs", total_UMIs_per_metacell)

    return daf
end

# The name of each metacell, or the empty string for a zero index.
function metacell_names(metacell_index_per_cell::AbstractVector{<:Integer})::Vector{String}
    return String[metacell_index > 0 ? "M$(metacell_index)" : "" for metacell_index in metacell_index_per_cell]
end

# The correlation of each marker gene between the cells and the metacells they are compared with, computed directly
# from its definition. Each cell is compared with the metacell its `compared_metacell` property names. If the cell is a
# part of this metacell, its own UMIs are taken out of it. A non-marker gene, or an undefined correlation (of constant
# values), is zero.
function expected_correlation_per_gene(
    daf::DafReader;
    compared_metacell::AbstractString,
    gene_fraction_regularization::AbstractFloat,
)::Vector{Float64}
    UMIs_per_cell_per_gene = Matrix(get_matrix(daf, "cell", "gene", "UMIs"))
    UMIs_per_metacell_per_gene = Matrix(get_matrix(daf, "metacell", "gene", "UMIs"))
    total_UMIs_per_cell = Vector(get_vector(daf, "cell", "total_UMIs"))
    total_UMIs_per_metacell = Vector(get_vector(daf, "metacell", "total_UMIs"))
    metacell_per_cell = Vector(get_vector(daf, "cell", "metacell"))
    compared_metacell_per_cell = Vector(get_vector(daf, "cell", compared_metacell))
    is_marker_per_gene = Vector(get_vector(daf, "gene", "is_marker"))
    name_per_metacell = axis_vector(daf, "metacell")

    correlation_per_gene = zeros(Float64, length(is_marker_per_gene))
    for gene_index in findall(is_marker_per_gene)
        cell_log_fractions = Float64[]
        metacell_log_fractions = Float64[]
        for (cell_index, metacell_name) in enumerate(compared_metacell_per_cell)
            if isempty(metacell_name)
                continue
            end
            metacell_index = findfirst(==(metacell_name), name_per_metacell)
            cell_UMIs = Int(UMIs_per_cell_per_gene[cell_index, gene_index])
            cell_total_UMIs = Int(total_UMIs_per_cell[cell_index])
            metacell_UMIs = Int(UMIs_per_metacell_per_gene[metacell_index, gene_index])
            metacell_total_UMIs = Int(total_UMIs_per_metacell[metacell_index])
            if metacell_per_cell[cell_index] == metacell_name
                metacell_UMIs -= cell_UMIs
                metacell_total_UMIs -= cell_total_UMIs
            end
            push!(cell_log_fractions, log2(cell_UMIs / cell_total_UMIs + gene_fraction_regularization))
            push!(metacell_log_fractions, log2(metacell_UMIs / metacell_total_UMIs + gene_fraction_regularization))
        end
        if !allequal(cell_log_fractions) && !allequal(metacell_log_fractions)
            correlation_per_gene[gene_index] = cor(cell_log_fractions, metacell_log_fractions)
        end
    end
    return correlation_per_gene
end

# A repository of 4 genes, the second excluded, and 3 metacells, with UMIs stored as `is_sparse` and with the
# `total_UMIs_per_metacell` (of the included genes).
function linear_fraction_daf(; is_sparse::Bool, total_UMIs_per_metacell::AbstractVector{<:Integer})::MemoryDaf
    daf = MemoryDaf(; name = "linear_fraction!")
    add_axis!(daf, "gene", ["A", "B", "C", "D"])
    add_axis!(daf, "metacell", ["M1", "M2", "M3"])
    set_vector!(daf, "gene", "is_excluded", Bool[false, true, false, false])
    UMIs_per_gene_per_metacell = UInt32[1 0 3; 2 5 0; 0 0 7; 4 1 0]
    set_matrix!(
        daf,
        "gene",
        "metacell",
        "UMIs",
        is_sparse ? sparse(UMIs_per_gene_per_metacell) : UMIs_per_gene_per_metacell,
    )
    set_vector!(daf, "metacell", "total_UMIs", total_UMIs_per_metacell)
    return daf
end

nested_test("analyze_metacells") do
    nested_test("knn distances leave the skeleton fractions query unchanged") do
        daf = dense_skeleton_fractions_daf()
        linear_fraction_per_skeleton_per_metacell = Matrix(get_query(daf, SKELETON_FRACTIONS_QUERY).array)
        compute_matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell!(daf; n_neighbors = 2)
        @test get_query(daf, SKELETON_FRACTIONS_QUERY).array == linear_fraction_per_skeleton_per_metacell
    end

    nested_test("log_linear_fraction_of_packed_daf") do
        mktempdir() do path
            # 10 000 metacells: each Float32 gene column (40 KB) clears the packed threshold.
            n_metacells = 10_000
            gene_fraction_regularization = 1.0f-5
            daf = FilesDaf(joinpath(path, "test.daf"), "w+"; name = "files!", packed = true)
            add_axis!(daf, "metacell", ["M$(index)" for index in 1:n_metacells])
            add_axis!(daf, "gene", ["X", "Y"])
            linear_fraction_per_metacell_per_gene = Float32[
                metacell_index * gene_index / (4 * n_metacells) for metacell_index in 1:n_metacells, gene_index in 1:2
            ]
            set_matrix!(daf, "metacell", "gene", "linear_fraction", linear_fraction_per_metacell_per_gene)
            compute_matrix_of_log_linear_fraction_per_gene_per_metacell!(daf; gene_fraction_regularization)
            @test isapprox(
                get_matrix(daf, "metacell", "gene", "log_linear_fraction"),
                log2.(linear_fraction_per_metacell_per_gene .+ gene_fraction_regularization),
            )
            return nothing
        end
    end

    nested_test("UMIs_per_gene_per_metacell") do
        daf = correlations_daf(; is_sparse = true)
        UMIs_per_gene_per_metacell = Matrix(get_matrix(daf, "gene", "metacell", "UMIs"))
        compute_matrix_of_UMIs_per_gene_per_metacell!(daf; overwrite = true)
        @test get_matrix(daf, "gene", "metacell", "UMIs") == UMIs_per_gene_per_metacell
    end

    nested_test("linear_fraction_per_gene_per_metacell") do
        total_UMIs_per_metacell = UInt64[5, 1, 10]
        # The fraction of each UMIs of an included gene, as `Float32` of the `Float64` quotient.
        expected_linear_fraction_per_metacell_per_gene = Float32[
            1/5 0 0 4/5
            0 0 0 1/1
            3/10 0 7/10 0
        ]

        nested_test("dense") do
            daf = linear_fraction_daf(; is_sparse = false, total_UMIs_per_metacell)
            compute_matrix_of_linear_fraction_per_gene_per_metacell!(daf)
            @test Matrix(get_matrix(daf, "metacell", "gene", "linear_fraction")) ==
                  expected_linear_fraction_per_metacell_per_gene
        end

        nested_test("sparse") do
            daf = linear_fraction_daf(; is_sparse = true, total_UMIs_per_metacell)
            compute_matrix_of_linear_fraction_per_gene_per_metacell!(daf)
            @test Matrix(get_matrix(daf, "metacell", "gene", "linear_fraction")) ==
                  expected_linear_fraction_per_metacell_per_gene
        end

        nested_test("no UMIs") do
            daf = linear_fraction_daf(; is_sparse = true, total_UMIs_per_metacell = UInt64[5, 0, 10])
            @test_throws "a metacell has no UMIs in the included genes" begin
                compute_matrix_of_linear_fraction_per_gene_per_metacell!(daf)
            end
        end
    end

    nested_test("correlation_per_gene_per_gene_of_subset_of_metacells") do
        daf = MemoryDaf(; name = "memory!")
        add_axis!(daf, "metacell", ["M$(index)" for index in 1:6])
        add_axis!(daf, "gene", ["X", "Y", "Z"])
        set_vector!(daf, "gene", "is_marker", [true, true, false])
        set_vector!(daf, "metacell", "is_chosen", [true, true, true, false, false, false])
        log_linear_fraction_per_gene_per_metacell = Float32[1 2 3 4 5 6; 2 1 4 3 6 5; 0 0 0 0 0 0]
        set_matrix!(daf, "gene", "metacell", "log_linear_fraction", log_linear_fraction_per_gene_per_metacell)
        compute_matrix_of_correlation_per_gene_per_gene_of_subset_of_metacells!(
            daf;
            metacells_subset = "@ metacell [ is_chosen ]",
            matrix_name = "by_query",
        )
        compute_matrix_of_correlation_per_gene_per_gene_of_subset_of_metacells!(
            daf;
            metacells_subset = get_vector(daf, "metacell", "is_chosen").array,
            matrix_name = "by_mask",
        )
        compute_matrix_of_correlation_per_gene_per_gene_of_subset_of_metacells!(daf; matrix_name = "by_all")
        by_query = get_matrix(daf, "gene", "gene", "by_query")
        @test by_query == get_matrix(daf, "gene", "gene", "by_mask")
        @test isapprox(by_query[1, 2], cor(Float32[1, 2, 3], Float32[2, 1, 4]))
        @test by_query[1, 2] != get_matrix(daf, "gene", "gene", "by_all")[1, 2]
        return nothing
    end

    nested_test("metacells_2d_umap") do
        daf = dense_skeleton_fractions_daf()
        compute_matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell!(daf; n_neighbors = 2)
        compute_metacells_2d_umap!(daf; n_neighbors = 2, rng = MersenneTwister(123456))
        @test all(isfinite, get_vector(daf, "metacell", "umap_x").array)
        @test all(isfinite, get_vector(daf, "metacell", "umap_y").array)
        return nothing
    end

    nested_test("dense_knn_distances") do
        daf = MemoryDaf(; name = "memory!")
        add_axis!(daf, "metacell", ["M1", "M2", "M3"])
        set_matrix!(daf, "metacell", "metacell", "knn_euclidean_skeleton_fold_distance", Float32[0 1 1; 1 0 1; 1 1 0])
        @test_throws chomp("""
                     the matrix: knn_euclidean_skeleton_fold_distance
                     for the rows axis: metacell
                     for the columns axis: metacell
                     is not sparse
                     in the daf data: memory!
                     """) compute_metacells_2d_umap!(daf; n_neighbors = 2)
        return nothing
    end

    nested_test("correlation_between_cells_and_metacells") do
        gene_fraction_regularization = 1e-4
        for is_sparse in (true, false)
            nested_test(is_sparse ? "sparse" : "dense") do
                daf = correlations_daf(; is_sparse)

                nested_test("punctuated") do
                    compute_vector_of_correlation_between_cells_and_punctuated_metacells_per_gene!(
                        daf;
                        gene_fraction_regularization,
                    )
                    correlation_per_gene =
                        Vector(get_vector(daf, "gene", "correlation_between_cells_and_punctuated_metacells"))
                    @test any(correlation_per_gene .!= 0)
                    @test isapprox(
                        correlation_per_gene,
                        expected_correlation_per_gene(
                            daf;
                            compared_metacell = "metacell",
                            gene_fraction_regularization,
                        );
                        atol = 1e-5,
                    )
                end

                nested_test("projected") do
                    compute_vector_of_correlation_between_cells_and_projected_punctuated_metacells_per_gene!(
                        daf;
                        gene_fraction_regularization,
                    )
                    correlation_per_gene =
                        Vector(get_vector(daf, "gene", "correlation_between_cells_and_projected_punctuated_metacells"))
                    @test any(correlation_per_gene .!= 0)
                    @test isapprox(
                        correlation_per_gene,
                        expected_correlation_per_gene(
                            daf;
                            compared_metacell = "projected_metacell",
                            gene_fraction_regularization,
                        );
                        atol = 1e-5,
                    )
                end
            end
        end

        # The cells' UMIs stored dense are an error naming the matrix.
        nested_test("dense_cells_UMIs") do
            daf = correlations_daf(; is_sparse = true)
            UMIs_per_cell_per_gene = Matrix(get_matrix(daf, "cell", "gene", "UMIs"))
            set_matrix!(daf, "cell", "gene", "UMIs", UMIs_per_cell_per_gene; overwrite = true)
            message = chomp("""
                            the matrix: UMIs
                            for the rows axis: gene
                            for the columns axis: cell
                            is not sparse
                            in the daf data: correlations!
                            """)
            @test_throws message compute_vector_of_correlation_between_cells_and_punctuated_metacells_per_gene!(
                daf;
                gene_fraction_regularization,
            )
            @test_throws message compute_vector_of_correlation_between_cells_and_projected_punctuated_metacells_per_gene!(
                daf;
                gene_fraction_regularization,
            )
        end
    end
end
