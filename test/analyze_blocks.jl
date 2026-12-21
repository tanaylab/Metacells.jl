import Metacells.AnalyzeBlocks.BaseNeighborhoodCells
import Metacells.AnalyzeBlocks.collect_gene_module_sharing!

# Six metacells in two blocks, with their linear fractions stored as a dense `Float32` metacell by gene matrix, so the
# query of the skeletons' fractions is a plain matrix, which `densify` returns itself.
function dense_skeleton_fractions_daf()::MemoryDaf
    daf = MemoryDaf(; name = "skeleton!")
    add_axis!(daf, "gene", ["G1", "G2", "G3"])
    add_axis!(daf, "metacell", ["M$(metacell_index)" for metacell_index in 1:6])
    add_axis!(daf, "block", ["B1", "B2"])
    set_vector!(daf, "gene", "is_skeleton", [true, true, false])
    set_vector!(daf, "metacell", "block", ["B1", "B2", "B1", "B2", "B1", "B2"])
    linear_fraction_per_gene_per_metacell = Float32[
        0.10 0.20 0.11 0.21 0.12 0.22
        0.30 0.05 0.31 0.06 0.32 0.07
        0.60 0.75 0.58 0.73 0.56 0.71
    ]
    set_matrix!(daf, "metacell", "gene", "linear_fraction", flipped(linear_fraction_per_gene_per_metacell))
    UMIs_per_gene_per_metacell = UInt32.(round.(linear_fraction_per_gene_per_metacell .* 1000))
    set_matrix!(daf, "gene", "metacell", "UMIs", UMIs_per_gene_per_metacell)
    set_vector!(daf, "metacell", "total_UMIs", vec(sum(UMIs_per_gene_per_metacell; dims = 1)))
    return daf
end

const SKELETON_FRACTIONS_QUERY = "@ gene [ is_skeleton ] @ metacell :: linear_fraction"

function markers_daf(; is_sparse::Bool)::MemoryDaf
    rng = MersenneTwister(123456)
    n_genes = 40
    n_metacells = 60
    n_blocks = 6

    daf = MemoryDaf(; name = "markers!")
    add_axis!(daf, "gene", ["G$(gene_index)" for gene_index in 1:n_genes])
    add_axis!(daf, "metacell", ["M$(metacell_index)" for metacell_index in 1:n_metacells])
    add_axis!(daf, "block", ["B$(block_index)" for block_index in 1:n_blocks])

    set_vector!(daf, "gene", "is_excluded", zeros(Bool, n_genes))
    set_vector!(daf, "gene", "is_marker", Bool[gene_index % 4 != 0 for gene_index in 1:n_genes])
    block_index_per_metacell = Int[(metacell_index - 1) % n_blocks + 1 for metacell_index in 1:n_metacells]
    set_vector!(daf, "metacell", "block", ["B$(block_index)" for block_index in block_index_per_metacell])

    scale_per_gene = rand(rng, 1:200, n_genes)
    UMIs_per_gene_per_metacell =
        UInt32.(round.(rand(rng, n_genes, n_metacells) .* scale_per_gene .* (rand(rng, n_genes, n_metacells) .< 0.6)))
    total_UMIs_per_metacell = vec(sum(UMIs_per_gene_per_metacell; dims = 1)) .+ UInt32(1000)
    linear_fraction_per_gene_per_metacell = Float32.(UMIs_per_gene_per_metacell ./ transpose(total_UMIs_per_metacell))
    log_linear_fraction_per_gene_per_metacell = log2.(linear_fraction_per_gene_per_metacell .+ 1.0f-5)

    set_vector!(daf, "metacell", "total_UMIs", total_UMIs_per_metacell)
    set_matrix!(
        daf,
        "gene",
        "metacell",
        "UMIs",
        is_sparse ? sparse(UMIs_per_gene_per_metacell) : UMIs_per_gene_per_metacell,
    )
    set_matrix!(
        daf,
        "gene",
        "metacell",
        "linear_fraction",
        is_sparse ? sparse(linear_fraction_per_gene_per_metacell) : linear_fraction_per_gene_per_metacell,
    )
    set_matrix!(daf, "gene", "metacell", "log_linear_fraction", log_linear_fraction_per_gene_per_metacell)

    # Not symmetric, so mixing up the base and the other block changes the neighborhoods.
    is_in_neighborhood_per_other_block_per_base_block = Bool[
        mod(other_block_index - base_block_index, n_blocks) in (0, 1, 2) for
        other_block_index in 1:n_blocks, base_block_index in 1:n_blocks
    ]
    set_matrix!(daf, "block", "block", "is_in_neighborhood", is_in_neighborhood_per_other_block_per_base_block)
    function is_in_environment(metacell_index::Integer, block_index::Integer)::Bool
        metacell_block_index = block_index_per_metacell[metacell_index]
        return is_in_neighborhood_per_other_block_per_base_block[metacell_block_index, block_index] ||
               is_in_neighborhood_per_other_block_per_base_block[block_index, metacell_block_index]
    end
    is_in_environment_per_metacell_per_block = Bool[
        is_in_environment(metacell_index, block_index) for metacell_index in 1:n_metacells, block_index in 1:n_blocks
    ]
    set_matrix!(daf, "metacell", "block", "is_in_environment", is_in_environment_per_metacell_per_block)

    return daf
end

# The markers of each block, from `compute_vector_of_is_marker_per_gene!` on a view of the metacells of its region.
function adapted_is_region_marker_per_gene_per_block(
    daf::DafReader,
    region_metacells_query::Function;
    parameters...,
)::Matrix{Bool}
    is_region_marker_per_gene_per_block = zeros(Bool, axis_length(daf, "gene"), axis_length(daf, "block"))
    for (block_index, block_name) in enumerate(axis_vector(daf, "block"))
        adapter(
            daf;
            input_axes = ["metacell" => region_metacells_query(block_name), "gene" => "@ gene [ is_marker ]"],
            input_data = [
                ("metacell", "total_UMIs") => "=",
                ("metacell", "gene", "UMIs") => "=",
                ("metacell", "gene", "linear_fraction") => "=",
                ("metacell", "gene", "log_linear_fraction") => "=",
                ("gene", "is_excluded") => "=",
                ("gene", "full_index") => "index",
            ],
            output_axes = [],
            output_data = [],
        ) do adapted
            compute_vector_of_is_marker_per_gene!(adapted; parameters...)
            full_index_per_gene = plain_array(get_vector(adapted, "gene", "full_index"))
            is_region_marker_per_gene_per_block[full_index_per_gene, block_index] =
                plain_array(get_vector(adapted, "gene", "is_marker"))
            return nothing
        end
    end
    return is_region_marker_per_gene_per_block
end

# The markers, computed directly from their definition.
function expected_is_marker_per_gene(
    daf::DafReader;
    min_marker_gene_max_fraction::AbstractFloat,
    min_marker_gene_range_fold::Real,
    min_marker_quantile::Real,
    min_significant_gene_UMIs::Integer,
    gene_fraction_regularization::AbstractFloat,
)::Vector{Bool}
    UMIs_per_gene_per_metacell = Matrix(get_matrix(daf, "gene", "metacell", "UMIs"))
    linear_fraction_per_gene_per_metacell = Matrix(get_matrix(daf, "gene", "metacell", "linear_fraction"))
    log_linear_fraction_per_gene_per_metacell = Matrix(get_matrix(daf, "gene", "metacell", "log_linear_fraction"))
    total_UMIs_per_metacell = Vector(get_vector(daf, "metacell", "total_UMIs"))
    is_excluded_per_gene = Vector(get_vector(daf, "gene", "is_excluded"))
    n_genes, n_metacells = size(UMIs_per_gene_per_metacell)
    is_marker_per_gene = Vector{Bool}(undef, n_genes)
    for gene_index in 1:n_genes
        log_linear_fraction_per_metacell = log_linear_fraction_per_gene_per_metacell[gene_index, :]
        if min_marker_quantile == 0
            log_minimal_fraction = minimum(log_linear_fraction_per_metacell)
        else
            log_minimal_fraction =
                Float32(sparse_quantile!(copy(log_linear_fraction_per_metacell), min_marker_quantile))
        end
        minimal_fraction = 2 ^ log_minimal_fraction - Float32(gene_fraction_regularization)
        range_fold = -Inf32
        for metacell_index in 1:n_metacells
            if UMIs_per_gene_per_metacell[gene_index, metacell_index] +
               minimal_fraction * total_UMIs_per_metacell[metacell_index] >= min_significant_gene_UMIs
                range_fold = max(range_fold, log_linear_fraction_per_metacell[metacell_index] - log_minimal_fraction)
            else
                range_fold = max(range_fold, 0.0f0)
            end
        end
        is_marker_per_gene[gene_index] =
            !is_excluded_per_gene[gene_index] &&
            maximum(linear_fraction_per_gene_per_metacell[gene_index, :]) >= min_marker_gene_max_fraction &&
            range_fold >= min_marker_gene_range_fold
    end
    return is_marker_per_gene
end

nested_test("analyze_blocks") do
    nested_test("types") do
        daf = MemoryDaf(; name = "types!")
        add_axis!(daf, "cell", ["C$(cell_index)" for cell_index in 1:6])
        add_axis!(daf, "metacell", ["M1", "M2", "M3"])
        add_axis!(daf, "block", ["B1", "B2"])
        set_vector!(daf, "cell", "metacell", ["M1", "M1", "M1", "M2", "M3", ""])
        set_vector!(daf, "metacell", "block", ["B1", "B1", "B2"])

        nested_test("type_per_block_by_cells") do
            # B1's cells are mostly of type T, though its metacells are one of each type.
            set_vector!(daf, "metacell", "type", ["T", "U", "U"])
            compute_vector_of_type_per_block_by_cells!(daf)
            @test get_vector(daf, "block", "type").array == ["T", "U"]
        end

        nested_test("type_per_cell_by_blocks") do
            set_vector!(daf, "block", "type", ["X", "Y"])
            compute_vector_of_type_per_cell_by_blocks!(daf)
            @test get_vector(daf, "cell", "type").array == ["X", "X", "X", "X", "Y", ""]
        end
    end

    nested_test("rms distances leave the skeleton fractions query unchanged") do
        daf = dense_skeleton_fractions_daf()
        linear_fraction_per_skeleton_per_metacell = Matrix(get_query(daf, SKELETON_FRACTIONS_QUERY).array)
        compute_matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block!(daf)
        @test get_query(daf, SKELETON_FRACTIONS_QUERY).array == linear_fraction_per_skeleton_per_metacell
    end

    nested_test("sums past 32 bits") do
        daf = MemoryDaf(; name = "sums!")
        add_axis!(daf, "gene", ["G1"])
        add_axis!(daf, "metacell", ["M1", "M2"])
        add_axis!(daf, "block", ["B1", "B2"])
        set_vector!(daf, "metacell", "block", ["B1", "B1"])
        set_vector!(daf, "metacell", "total_UMIs", UInt32[3_000_000_000, 3_000_000_000])
        set_vector!(daf, "block", "total_UMIs", UInt32[3_000_000_000, 3_000_000_000])
        set_matrix!(daf, "gene", "metacell", "UMIs", UInt32[3_000_000_000 3_000_000_000])
        set_matrix!(daf, "block", "block", "is_in_neighborhood", trues(2, 2))
        set_matrix!(daf, "metacell", "block", "is_in_environment", trues(2, 2))

        nested_test("UMIs per gene per block") do
            compute_matrix_of_UMIs_per_gene_per_block!(daf)
            @test get_matrix(daf, "gene", "block", "UMIs") == [6_000_000_000 0]
        end

        nested_test("total neighborhood UMIs") do
            compute_vector_of_total_neighborhood_UMIs_per_block!(daf)
            @test get_vector(daf, "block", "total_neighborhood_UMIs") == [6_000_000_000, 6_000_000_000]
        end

        nested_test("total environment UMIs") do
            compute_vector_of_total_environment_UMIs_per_block!(daf)
            @test get_vector(daf, "block", "total_environment_UMIs") == [6_000_000_000, 6_000_000_000]
        end
    end

    nested_test("neighborhoods normalize the confusion by the included block") do
        # Half of B1's 10 cells are closest to B2. They are half of B1, so B1 and B2 are neighbors, though they are only
        # 0.5% of B2's 1000 cells.
        daf = MemoryDaf(; name = "neighborhoods!")
        add_axis!(daf, "block", ["B1", "B2", "B3"])
        set_vector!(daf, "block", "n_cells", UInt32[10, 1000, 1000])
        set_vector!(daf, "block", "n_metacells", UInt32[1, 1, 1])
        set_vector!(daf, "block", "total_UMIs", UInt32[1000, 1000, 1000])
        set_matrix!(
            daf,
            "block",
            "block",
            "confusion_by_closest_by_pertinent_markers",
            UInt32[5 0 0; 5 1000 0; 0 0 1000],
        )
        set_matrix!(daf, "block", "block", "rms_euclidean_skeleton_fold_distance", zeros(Float32, 3, 3))
        compute_matrix_of_is_in_neighborhood_per_block_per_block!(
            daf;
            min_blocks_in_neighborhood = 1,
            min_metacells_in_neighborhood = 1,
            min_total_UMIs_in_neighborhood = 1,
            max_blocks_in_neighborhood = 2,
            max_metacells_in_neighborhood = 10,
            max_total_UMIs_in_neighborhood = 1_000_000,
        )
        @test get_matrix(daf, "block", "block", "is_in_neighborhood") == Bool[1 1 0; 1 1 0; 0 0 1]
    end

    nested_test("closest block by pertinent markers") do
        # C1 and C4 are like B1, and C2 and C3 are like B2.
        daf = MemoryDaf(; name = "closest!")
        add_axis!(daf, "gene", ["G1", "G2", "G3"])
        add_axis!(daf, "cell", ["C1", "C2", "C3", "C4"])
        add_axis!(daf, "block", ["B1", "B2"])
        set_vector!(daf, "gene", "is_marker", [true, true, true])
        set_vector!(daf, "gene", "is_lateral", [false, false, false])
        set_matrix!(daf, "gene", "block", "linear_fraction", Float32[0.8 0.1; 0.1 0.1; 0.1 0.8])
        set_matrix!(daf, "gene", "cell", "UMIs", sparse(UInt32[80 10 10 80; 10 10 10 10; 10 80 80 10]))
        set_vector!(daf, "cell", "total_UMIs", UInt32[100, 100, 100, 100])

        nested_test("all cells") do
            compute_vector_of_block_closest_by_pertinent_markers_per_cell!(daf)
            @test get_vector(daf, "cell", "block.closest_by_pertinent_markers").array == ["B1", "B2", "B2", "B1"]
        end

        nested_test("excluded cells") do
            set_vector!(daf, "cell", "is_excluded", [false, true, false, true])
            compute_vector_of_block_closest_by_pertinent_markers_per_cell!(daf)
            @test get_vector(daf, "cell", "block.closest_by_pertinent_markers").array == ["B1", "", "B2", ""]
        end

        # A sparse mask of fewer than 64 cells with `UInt64` indices has `UInt64` axes.
        nested_test("excluded cells with UInt64 indices") do
            set_vector!(daf, "cell", "is_excluded", SparseVector{Bool, UInt64}(4, UInt64[2, 4], [true, true]))
            compute_vector_of_block_closest_by_pertinent_markers_per_cell!(daf)
            @test get_vector(daf, "cell", "block.closest_by_pertinent_markers").array == ["B1", "", "B2", ""]
        end
    end

    # More cells than two tiles, and more blocks than a strip, the last tile and strip partial. The expected closest
    # blocks are computed cell by cell, with the same arithmetic.
    nested_test("closest block of tiles of cells and strips of blocks") do
        rng = MersenneTwister(1)
        n_genes, n_cells, n_blocks = 40, 600, 1500
        daf = MemoryDaf(; name = "closest_tiles!")
        add_axis!(daf, "gene", ["G$(index)" for index in 1:n_genes])
        add_axis!(daf, "cell", ["C$(index)" for index in 1:n_cells])
        add_axis!(daf, "block", ["B$(index)" for index in 1:n_blocks])
        is_marker_per_gene = [gene_index % 4 != 0 for gene_index in 1:n_genes]
        is_lateral_per_gene = [gene_index % 5 == 0 for gene_index in 1:n_genes]
        is_excluded_per_cell = [cell_index % 7 == 0 for cell_index in 1:n_cells]
        linear_fraction_per_gene_per_block = rand(rng, Float32, n_genes, n_blocks) .* 0.05f0
        UMIs_per_gene_per_cell = UInt32.(rand(rng, 0:20, n_genes, n_cells) .* (rand(rng, n_genes, n_cells) .< 0.3))
        total_UMIs_per_cell = UInt32.(vec(sum(UMIs_per_gene_per_cell; dims = 1))) .+ UInt32(100)
        set_vector!(daf, "gene", "is_marker", is_marker_per_gene)
        set_vector!(daf, "gene", "is_lateral", is_lateral_per_gene)
        set_vector!(daf, "cell", "is_excluded", is_excluded_per_cell)
        set_matrix!(daf, "gene", "block", "linear_fraction", linear_fraction_per_gene_per_block)
        set_matrix!(daf, "gene", "cell", "UMIs", sparse(UMIs_per_gene_per_cell))
        set_vector!(daf, "cell", "total_UMIs", total_UMIs_per_cell)

        regularization = GENE_FRACTION_REGULARIZATION_FOR_CELLS
        indices_of_pertinent_markers = findall(is_marker_per_gene .& .!is_lateral_per_gene)
        shifted_log_linear_fraction_per_block_per_pertinent_marker = log2.(
            1 .+ permutedims(linear_fraction_per_gene_per_block[indices_of_pertinent_markers, :]) ./ regularization,
        )
        squared_norm_per_block =
            vec(sum(value -> Float64(value)^2, shifted_log_linear_fraction_per_block_per_pertinent_marker; dims = 2))
        expected_closest_block_per_cell = map(1:n_cells) do cell_index
            if is_excluded_per_cell[cell_index]
                return ""
            end
            score_per_block = copy(squared_norm_per_block)
            scale = 1.0f0 / (total_UMIs_per_cell[cell_index] * regularization)
            for (pertinent_marker_position, gene_index) in enumerate(indices_of_pertinent_markers)
                UMIs = UMIs_per_gene_per_cell[gene_index, cell_index]
                if UMIs > 0
                    weight = Float64(2 * log2(1 + UMIs * scale))
                    score_per_block .= fma.(
                        -weight,
                        Float64.(
                            view(
                                shifted_log_linear_fraction_per_block_per_pertinent_marker,
                                :,
                                pertinent_marker_position,
                            ),
                        ),
                        score_per_block,
                    )
                end
            end
            return "B$(argmin(score_per_block))"
        end

        compute_vector_of_block_closest_by_pertinent_markers_per_cell!(daf)
        @test get_vector(daf, "cell", "block.closest_by_pertinent_markers").array == expected_closest_block_per_cell
    end

    nested_test("closest block with no blocks") do
        daf = MemoryDaf(; name = "no_blocks!")
        add_axis!(daf, "gene", ["G1", "G2"])
        add_axis!(daf, "cell", ["C1", "C2"])
        add_axis!(daf, "block", String[])
        set_vector!(daf, "gene", "is_marker", [true, true])
        set_vector!(daf, "gene", "is_lateral", [false, false])
        set_matrix!(daf, "gene", "block", "linear_fraction", zeros(Float32, 2, 0))
        set_matrix!(daf, "gene", "cell", "UMIs", sparse(UInt32[1 0; 0 2]))
        set_vector!(daf, "cell", "total_UMIs", UInt32[10, 20])
        @test_throws "no blocks to pick the closest block from" begin
            compute_vector_of_block_closest_by_pertinent_markers_per_cell!(daf)
        end
    end

    # Many improved base blocks with the same cells, so each mean is the fraction of a single base block. Of each base
    # block's 5 cells, 1 is in B1 and 2 are in B2, where the gene is in a module, and 2 are in B3, where it isn't. After
    # them, a base block with no base correlation and one whose correlation barely changed are skipped. Of the degraded
    # base blocks, one has the same cells, one has no cells, and one has only cells of B3.
    nested_test("module sharing sums in float64") do
        n_improved_base_blocks = 10_000
        mean_no_module_fraction_per_side_per_gene = ones(Float32, 2, 1)
        mean_shared_fraction_per_regulator_per_gene_per_side = [zeros(Float32, 2, 1), zeros(Float32, 2, 1)]
        collect_gene_module_sharing!(;
            gene_index = 1,
            mean_no_module_fraction_per_side_per_gene,
            mean_shared_fraction_per_regulator_per_gene_per_side,
            base_correlation_per_base_block = [fill(0.5f0, n_improved_base_blocks); Float32[0, 0.5, 0.5, 0.5, 0.5]],
            correlation_per_base_block = [fill(0.9f0, n_improved_base_blocks); Float32[0.9, 0.55, 0.1, 0.1, 0.1]],
            n_base_blocks_per_side = Vector{Int}(undef, 2),
            n_modular_base_blocks_per_side = Vector{Int}(undef, 2),
            no_module_fraction_sum_per_side = Vector{Float64}(undef, 2),
            shared_fraction_sum_per_regulator_per_side = Matrix{Float64}(undef, 2, 2),
            min_changed_correlation = 0.1,
            cells_of_base_blocks = BaseNeighborhoodCells(
                [[Int32[1, 2, 3] for _ in 1:(n_improved_base_blocks + 3)]; [Int32[1, 2, 3], Int32[3]]],
                [[Int32[1, 2, 2] for _ in 1:(n_improved_base_blocks + 3)]; [Int32[0, 0, 0], Int32[2]]],
            ),
            module_index_per_block_per_gene = reshape(Int32[1, 1, 0], 3, 1),
            regulator_positions_per_module_per_block = [[Int32[1]], [Int32[2]], Vector{Int32}[]],
        )
        @test mean_no_module_fraction_per_side_per_gene == reshape(Float32[0.4, 0.7], 2, 1)
        @test mean_shared_fraction_per_regulator_per_gene_per_side[1] == reshape(Float32[1 / 3, 2 / 3], 2, 1)
        @test mean_shared_fraction_per_regulator_per_gene_per_side[2] == reshape(Float32[1 / 3, 2 / 3], 2, 1)
    end

    nested_test("excluded genes are never markers") do
        # With no thresholds, every gene which is not excluded is a marker.
        daf = markers_daf(; is_sparse = true)
        is_excluded_per_gene = Bool[gene_index % 3 == 0 for gene_index in 1:axis_length(daf, "gene")]
        set_vector!(daf, "gene", "is_excluded", is_excluded_per_gene; overwrite = true)
        compute_vector_of_is_marker_per_gene!(
            daf;
            min_marker_gene_max_fraction = 0.0,
            min_marker_gene_range_fold = 0,
            overwrite = true,
        )
        @test Vector(get_vector(daf, "gene", "is_marker")) == .!is_excluded_per_gene
    end

    nested_test("markers") do
        for is_sparse in (true, false), min_marker_quantile in (0.1, 0)
            parameters = (;
                min_marker_gene_max_fraction = 2^-8,
                min_marker_gene_range_fold = 1.0,
                min_marker_quantile,
                min_significant_gene_UMIs = 10,
                gene_fraction_regularization = 1e-5,
            )
            nested_test("$(is_sparse ? "sparse" : "dense") $(min_marker_quantile == 0 ? "min" : "quantile")") do
                daf = markers_daf(; is_sparse)

                nested_test("global") do
                    compute_vector_of_is_marker_per_gene!(daf; parameters..., overwrite = true)
                    is_marker_per_gene = Vector(get_vector(daf, "gene", "is_marker"))
                    @test is_marker_per_gene == expected_is_marker_per_gene(daf; parameters...)
                    @test 0 < sum(is_marker_per_gene) < length(is_marker_per_gene)
                end

                nested_test("neighborhood") do
                    expected_is_neighborhood_marker_per_gene_per_block = adapted_is_region_marker_per_gene_per_block(
                        daf,
                        block_name -> "@ metacell [ block :: is_in_neighborhood @| $(block_name) ]";
                        parameters...,
                    )
                    compute_matrix_of_is_neighborhood_marker_per_gene_per_block!(daf; parameters...)
                    is_neighborhood_marker_per_gene_per_block =
                        Matrix(get_matrix(daf, "gene", "block", "is_neighborhood_marker"))
                    @test is_neighborhood_marker_per_gene_per_block ==
                          expected_is_neighborhood_marker_per_gene_per_block
                    @test 0 <
                          sum(is_neighborhood_marker_per_gene_per_block) <
                          sum(get_vector(daf, "gene", "is_marker")) * axis_length(daf, "block")
                end

                nested_test("environment") do
                    expected_is_environment_marker_per_gene_per_block = adapted_is_region_marker_per_gene_per_block(
                        daf,
                        block_name -> "@ metacell [ is_in_environment @ block = $(block_name) ]";
                        parameters...,
                    )
                    compute_matrix_of_is_environment_marker_per_gene_per_block!(daf; parameters...)
                    is_environment_marker_per_gene_per_block =
                        Matrix(get_matrix(daf, "gene", "block", "is_environment_marker"))
                    @test is_environment_marker_per_gene_per_block == expected_is_environment_marker_per_gene_per_block
                    @test 0 <
                          sum(is_environment_marker_per_gene_per_block) <
                          sum(get_vector(daf, "gene", "is_marker")) * axis_length(daf, "block")
                end
            end
        end
    end
end
