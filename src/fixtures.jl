# Write the properties that the workload's cases take as inputs into a `Daf` data set, in small consistent groups. Each
# case's fixture adds the groups its contract needs. Each property is stored with the type, layout and sparse index type
# of a real metacells repository, since Julia compiles separately for each of these. The values follow simple closed
# forms: two programs of genes whose levels rise and fall across the metacells, so the computations find real structure.
# The sizes are just large enough for the defaults of the pipeline's steps (e.g. 20 metacells in a neighborhood).
module Fixtures

using DataAxesFormats
using SparseArrays

export add_blocks!
export add_cells!
export add_markers!
export add_metacell_layout!
export add_metacell_per_cell!
export add_metacells!
export add_modules!
export add_neighborhoods!
export add_projection!
export add_types!
export sparsify_metacells_UMIs!

# The genes of each program, by index. G11 is lateral, and G12 is excluded.
const RISING_GENES = 1:5
const FALLING_GENES = 6:10
const LATERAL_GENE = 11
const EXCLUDED_GENE = 12
const N_GENES = 12

const N_METACELLS = 48
const N_CELLS_PER_METACELL = 16
const N_CELLS = N_METACELLS * N_CELLS_PER_METACELL
const N_BLOCKS = 8
const N_METACELLS_PER_BLOCK = div(N_METACELLS, N_BLOCKS)

const GENE_NAMES = String["G$(lpad(gene_index, 2, '0'))" for gene_index in 1:N_GENES]
const METACELL_NAMES = String["M$(lpad(metacell_index, 2, '0'))" for metacell_index in 1:N_METACELLS]
const CELL_NAMES = String["C$(lpad(cell_index, 3, '0'))" for cell_index in 1:N_CELLS]
const BLOCK_NAMES = String["B$(block_index)" for block_index in 1:N_BLOCKS]
const MODULE_NAMES = ["G01.MOD", "G06.MOD"]
const TYPE_NAMES = ["T1", "T2"]

const METACELL_INDEX_PER_CELL = Int[div(cell_index - 1, N_CELLS_PER_METACELL) + 1 for cell_index in 1:N_CELLS]
const BLOCK_INDEX_PER_METACELL =
    Int[div(metacell_index - 1, N_METACELLS_PER_BLOCK) + 1 for metacell_index in 1:N_METACELLS]

# The level of each gene in each cell: a rising gene follows its metacell's index, a falling one the reverse, the
# lateral gene cycles, and the excluded gene stays low. The cells of a metacell differ a little, so the genes correlate
# across cells too.
function level_per_gene_per_cell()::Matrix{Float32}
    level_per_gene_per_cell = Matrix{Float32}(undef, N_GENES, N_CELLS)
    for cell_index in 1:N_CELLS
        metacell_index = METACELL_INDEX_PER_CELL[cell_index]
        cell_factor = 1 + 0.25f0 * mod(cell_index, N_CELLS_PER_METACELL)
        for gene_index in 1:N_GENES
            if gene_index in RISING_GENES
                level = metacell_index + gene_index - 1
            elseif gene_index in FALLING_GENES
                level = N_METACELLS + 1 - metacell_index + gene_index - 6
            elseif gene_index == LATERAL_GENE
                level = 1 + 4 * mod(metacell_index, 3)
            else
                level = 1
            end
            level_per_gene_per_cell[gene_index, cell_index] = level * cell_factor
        end
    end
    return level_per_gene_per_cell
end

# The cells' UMIs, summed over the cells of each metacell. The excluded gene has no UMIs.
function UMIs_per_gene_per_metacell(UMIs_per_gene_per_cell::AbstractMatrix{UInt32})::Matrix{UInt32}
    UMIs_per_gene_per_metacell = zeros(UInt32, N_GENES, N_METACELLS)
    for cell_index in 1:N_CELLS
        UMIs_per_gene_per_metacell[:, METACELL_INDEX_PER_CELL[cell_index]] .+= UMIs_per_gene_per_cell[:, cell_index]
    end
    UMIs_per_gene_per_metacell[EXCLUDED_GENE, :] .= 0
    return UMIs_per_gene_per_metacell
end

# The UMIs of each gene in each cell, sparse with `Int32` indices, as an AnnData import stores them.
function cells_UMIs()::SparseMatrixCSC{UInt32, Int32}
    return SparseMatrixCSC{UInt32, Int32}(sparse(round.(UInt32, 20 .* level_per_gene_per_cell())))
end

# A mask of `n_entries` which is set at the `indices`, sparse with `I` indices, as real repositories store masks. A real
# gene mask has `UInt16` indices. A real cell mask has `UInt32` indices once there are more than 65,535 cells.
function sparse_mask(
    n_entries::Integer,
    indices::AbstractVector{<:Integer},
    ::Type{I},
)::SparseVector{Bool, I} where {I <: Unsigned}
    return SparseVector(n_entries, I.(indices), fill(true, length(indices)))
end

# A mask of the genes whose indices satisfy the `predicate`.
function gene_mask(predicate::Function)::Vector{Bool}
    return Bool[predicate(gene_index) for gene_index in 1:N_GENES]
end

# The type of each of `n_entries`, alternating between the two types.
function alternating_types(n_entries::Integer)::Vector{String}
    return String[TYPE_NAMES[mod(entry_index - 1, 2) + 1] for entry_index in 1:n_entries]
end

# Add the `gene` and `cell` axes, with the cells' UMIs and the masks a repository starts with.
Base.@nospecializeinfer function add_cells!(@nospecialize(daf::DafWriter))::Nothing
    add_axis!(daf, "gene", GENE_NAMES)
    add_axis!(daf, "cell", CELL_NAMES)
    UMIs_per_gene_per_cell = cells_UMIs()
    is_excluded_per_cell = sparse_mask(N_CELLS, Int[], UInt32)
    is_excluded_per_gene = sparse_mask(N_GENES, [EXCLUDED_GENE], UInt16)
    is_lateral_per_gene = sparse_mask(N_GENES, [LATERAL_GENE], UInt16)
    set_matrix!(daf, "gene", "cell", "UMIs", UMIs_per_gene_per_cell)  # NOJET
    set_vector!(daf, "cell", "total_UMIs", UInt32.(vec(sum(UMIs_per_gene_per_cell; dims = 1))))
    set_vector!(daf, "cell", "is_excluded", is_excluded_per_cell)  # NOJET
    set_vector!(daf, "gene", "is_excluded", is_excluded_per_gene)  # NOJET
    set_vector!(daf, "gene", "is_lateral", is_lateral_per_gene)
    set_vector!(daf, "gene", "is_forbidden", gene_mask(gene_index -> gene_index == LATERAL_GENE))
    set_vector!(daf, "gene", "is_regulator", gene_mask(gene_index -> gene_index in (1, 6)))
    set_vector!(daf, "gene", "is_transcription_factor", gene_mask(gene_index -> gene_index in (1, 2, 6)))
    set_vector!(daf, "gene", "ensembl", String["ENSG$(lpad(gene_index, 11, '0'))" for gene_index in 1:N_GENES])
    return nothing
end

# Add the `metacell` axis, with the cells' metacells.
Base.@nospecializeinfer function add_metacell_per_cell!(@nospecialize(daf::DafWriter))::Nothing
    add_axis!(daf, "metacell", METACELL_NAMES)
    set_vector!(daf, "cell", "metacell", METACELL_NAMES[METACELL_INDEX_PER_CELL])
    return nothing
end

# Add the `metacell` axis, with the cells' metacells, and the metacells' UMIs and fractions.
Base.@nospecializeinfer function add_metacells!(@nospecialize(daf::DafWriter))::Nothing
    add_metacell_per_cell!(daf)
    UMIs_per_gene_per_metacell = Fixtures.UMIs_per_gene_per_metacell(cells_UMIs())
    total_UMIs_per_metacell = vec(sum(UMIs_per_gene_per_metacell; dims = 1))
    linear_fraction_per_gene_per_metacell = Float32.(UMIs_per_gene_per_metacell ./ transpose(total_UMIs_per_metacell))
    set_vector!(daf, "metacell", "n_cells", fill(UInt32(N_CELLS_PER_METACELL), N_METACELLS))
    set_vector!(daf, "metacell", "total_UMIs", total_UMIs_per_metacell)
    set_matrix!(daf, "gene", "metacell", "UMIs", UMIs_per_gene_per_metacell)
    set_matrix!(daf, "gene", "metacell", "linear_fraction", linear_fraction_per_gene_per_metacell)
    set_matrix!(daf, "gene", "metacell", "log_linear_fraction", log2.(linear_fraction_per_gene_per_metacell .+ 1.0f-5))
    return nothing
end

# Store the metacells' UMIs sparse, with `UInt32` indices. `bestify` stores them this way when they are sparse enough
# (e.g. in hspc), and dense otherwise (e.g. in cd34), so the workload covers both.
Base.@nospecializeinfer function sparsify_metacells_UMIs!(@nospecialize(daf::DafWriter))::Nothing
    UMIs_per_gene_per_metacell = Fixtures.UMIs_per_gene_per_metacell(cells_UMIs())
    sparse_UMIs_per_gene_per_metacell = SparseMatrixCSC{UInt32, UInt32}(sparse(UMIs_per_gene_per_metacell))
    set_matrix!(daf, "gene", "metacell", "UMIs", sparse_UMIs_per_gene_per_metacell; overwrite = true)  # NOJET
    return nothing
end

# Add the genes' marker masks and ranks, the skeletons (`G01` and `G06`), and the markers' correlations.
Base.@nospecializeinfer function add_markers!(@nospecialize(daf::DafWriter))::Nothing
    is_marker_per_gene = gene_mask(gene_index -> gene_index in RISING_GENES || gene_index in FALLING_GENES)
    set_vector!(daf, "gene", "is_marker", is_marker_per_gene)
    set_vector!(daf, "gene", "marker_rank", UInt32[is_marker ? 1 : typemax(UInt32) for is_marker in is_marker_per_gene])
    set_vector!(daf, "gene", "is_skeleton", gene_mask(gene_index -> gene_index in (1, 6)))
    set_vector!(daf, "gene", "is_correlated_with_skeleton", is_marker_per_gene)
    correlation_per_gene_per_gene = zeros(Float32, N_GENES, N_GENES)
    for first_gene_index in 1:N_GENES, second_gene_index in 1:N_GENES
        if is_marker_per_gene[first_gene_index] && is_marker_per_gene[second_gene_index]
            is_same_program = (first_gene_index in RISING_GENES) == (second_gene_index in RISING_GENES)
            correlation_per_gene_per_gene[first_gene_index, second_gene_index] = is_same_program ? 0.9f0 : -0.9f0
        end
    end
    correlation_between_markers = SparseMatrixCSC{Float32, UInt32}(sparse(correlation_per_gene_per_gene))
    set_matrix!(daf, "gene", "gene", "correlation_between_markers", correlation_between_markers)  # NOJET
    return nothing
end

# Add the metacells' UMAP coordinates and their skeleton fold distances to their nearest neighbors.
Base.@nospecializeinfer function add_metacell_layout!(@nospecialize(daf::DafWriter))::Nothing
    for (axis_index, axis_name) in enumerate(("u", "v", "w", "x", "y"))
        umap_per_metacell = Float32[metacell_index * axis_index for metacell_index in 1:N_METACELLS]
        set_vector!(daf, "metacell", "umap_$(axis_name)", umap_per_metacell)
    end
    distance_per_metacell_per_metacell = zeros(Float32, N_METACELLS, N_METACELLS)
    for metacell_index in 1:N_METACELLS
        for other_index in (metacell_index - 1, metacell_index + 1)
            if 1 <= other_index <= N_METACELLS
                distance_per_metacell_per_metacell[other_index, metacell_index] = 0.5f0
            end
        end
    end
    knn_distance = SparseMatrixCSC{Float32, Int64}(sparse(distance_per_metacell_per_metacell))
    set_matrix!(daf, "metacell", "metacell", "knn_euclidean_skeleton_fold_distance", knn_distance)
    return nothing
end

# Add the `block` axis, with the metacells' blocks, the blocks' sizes, UMIs and fractions, and their skeleton fold
# distances.
Base.@nospecializeinfer function add_blocks!(@nospecialize(daf::DafWriter))::Nothing
    add_axis!(daf, "block", BLOCK_NAMES)
    set_vector!(daf, "metacell", "block", BLOCK_NAMES[BLOCK_INDEX_PER_METACELL])
    UMIs_per_gene_per_metacell = Fixtures.UMIs_per_gene_per_metacell(cells_UMIs())
    UMIs_per_gene_per_block = zeros(UInt64, N_GENES, N_BLOCKS)
    for metacell_index in 1:N_METACELLS
        UMIs_per_gene_per_block[:, BLOCK_INDEX_PER_METACELL[metacell_index]] .+=
            UMIs_per_gene_per_metacell[:, metacell_index]
    end
    total_UMIs_per_block = vec(sum(UMIs_per_gene_per_block; dims = 1))
    linear_fraction_per_gene_per_block = Float32.(UMIs_per_gene_per_block ./ transpose(total_UMIs_per_block))
    set_vector!(daf, "block", "n_metacells", fill(UInt32(N_METACELLS_PER_BLOCK), N_BLOCKS))
    set_vector!(daf, "block", "n_cells", fill(UInt32(N_METACELLS_PER_BLOCK * N_CELLS_PER_METACELL), N_BLOCKS))
    set_vector!(daf, "block", "total_UMIs", total_UMIs_per_block)
    set_matrix!(daf, "gene", "block", "UMIs", UMIs_per_gene_per_block)
    set_matrix!(daf, "gene", "block", "linear_fraction", linear_fraction_per_gene_per_block)
    distance_per_metacell_per_block = Float32[
        abs(BLOCK_INDEX_PER_METACELL[metacell_index] - block_index) for
        metacell_index in 1:N_METACELLS, block_index in 1:N_BLOCKS
    ]
    distance_per_block_per_block =
        Float32[abs(row_index - column_index) for row_index in 1:N_BLOCKS, column_index in 1:N_BLOCKS]
    confusion_per_block_per_block =
        UInt32[row_index == column_index ? 10 : 1 for row_index in 1:N_BLOCKS, column_index in 1:N_BLOCKS]
    set_matrix!(daf, "metacell", "block", "rms_euclidean_skeleton_fold_distance", distance_per_metacell_per_block)
    set_matrix!(daf, "block", "block", "rms_euclidean_skeleton_fold_distance", distance_per_block_per_block)
    set_matrix!(daf, "block", "block", "confusion_by_closest_by_pertinent_markers", confusion_per_block_per_block)
    return nothing
end

# Add the blocks' neighborhoods and environments (every block and every metacell is in each), their sizes and UMIs, and
# the genes' marker masks in them.
Base.@nospecializeinfer function add_neighborhoods!(@nospecialize(daf::DafWriter))::Nothing
    set_matrix!(daf, "block", "block", "is_in_neighborhood", fill(true, N_BLOCKS, N_BLOCKS))
    set_matrix!(daf, "metacell", "block", "is_in_environment", fill(true, N_METACELLS, N_BLOCKS))
    total_UMIs = sum(UMIs_per_gene_per_metacell(cells_UMIs()))::UInt64
    for kind in ("neighborhood", "environment")
        set_vector!(daf, "block", "n_$(kind)_metacells", fill(UInt32(N_METACELLS), N_BLOCKS))
        set_vector!(daf, "block", "n_$(kind)_cells", fill(UInt32(N_CELLS), N_BLOCKS))
        set_vector!(daf, "block", "total_$(kind)_UMIs", fill(UInt64(total_UMIs), N_BLOCKS))
    end
    set_vector!(daf, "block", "n_neighborhood_blocks", fill(UInt32(N_BLOCKS), N_BLOCKS))
    is_marker_per_gene = gene_mask(gene_index -> gene_index != EXCLUDED_GENE)
    is_marker_per_gene_per_block = SparseMatrixCSC{Bool, UInt32}(sparse(repeat(is_marker_per_gene, 1, N_BLOCKS)))
    for name in (
        "is_neighborhood_marker",
        "is_environment_marker",
        "is_environment_distinct",
        "is_correlated_with_skeleton_in_environment",
    )
        set_matrix!(daf, "gene", "block", name, is_marker_per_gene_per_block)  # NOJET
    end
    return nothing
end

# Add the `module` axis, with a module per program in each block, the modules' statistics in the environments, and the
# cells' and metacells' module distances.
Base.@nospecializeinfer function add_modules!(@nospecialize(daf::DafWriter))::Nothing
    n_modules = length(MODULE_NAMES)
    add_axis!(daf, "module", MODULE_NAMES)
    set_vector!(daf, "module", "gene.anchor", ["G01", "G06"])
    module_per_gene = String[
        gene_index in RISING_GENES ? MODULE_NAMES[1] : gene_index in FALLING_GENES ? MODULE_NAMES[2] : "" for
        gene_index in 1:N_GENES
    ]
    set_matrix!(daf, "gene", "block", "module", repeat(module_per_gene, 1, N_BLOCKS))
    set_matrix!(daf, "module", "block", "is_found", fill(true, n_modules, N_BLOCKS))
    set_vector!(daf, "block", "n_modules", fill(UInt32(n_modules), N_BLOCKS))
    n_genes = SparseMatrixCSC{UInt32, UInt16}(sparse(fill(UInt32(length(RISING_GENES)), n_modules, N_BLOCKS)))
    mean_fraction = SparseMatrixCSC{Float32, UInt16}(sparse(fill(0.4f0, n_modules, N_BLOCKS)))
    std_fraction = SparseMatrixCSC{Float32, UInt16}(sparse(fill(0.1f0, n_modules, N_BLOCKS)))
    cells_dispersion = SparseMatrixCSC{Float32, UInt16}(sparse(fill(1.5f0, n_modules, N_METACELLS)))
    set_matrix!(daf, "module", "block", "n_genes", n_genes)  # NOJET
    set_matrix!(daf, "module", "block", "mean_linear_fraction_in_environment_cells", mean_fraction)  # NOJET
    set_matrix!(daf, "module", "block", "std_linear_fraction_in_environment_cells", std_fraction)
    set_matrix!(daf, "module", "metacell", "cells_dispersion", cells_dispersion)
    for (block_index, block_name) in enumerate(BLOCK_NAMES)
        z_score = SparseMatrixCSC{Float32, UInt16}(
            sparse(
                Float32[
                    (metacell_index - block_index) / N_METACELLS * (module_index == 1 ? 1 : -1) for
                    metacell_index in 1:N_METACELLS, module_index in 1:n_modules
                ],
            ),
        )
        set_matrix!(daf, "metacell", "module", "$(block_name)_mean_cells_z_score", z_score; relayout = false)
    end
    set_vector!(daf, "cell", "metacell_modules_z_score", fill(0.5f0, N_CELLS))
    set_vector!(daf, "metacell", "mean_euclidean_modules_cells_distance", fill(1.0f0, N_METACELLS))
    set_vector!(daf, "metacell", "std_euclidean_modules_cells_distance", fill(0.25f0, N_METACELLS))
    return nothing
end

# Add each cell's projection (to its own metacell and block), and the cells' outlier masks.
Base.@nospecializeinfer function add_projection!(@nospecialize(daf::DafWriter))::Nothing
    block_name_per_cell = BLOCK_NAMES[BLOCK_INDEX_PER_METACELL[METACELL_INDEX_PER_CELL]]
    is_base_outlier_per_cell = sparse_mask(N_CELLS, Int[], UInt32)
    set_vector!(daf, "cell", "projected_metacell", METACELL_NAMES[METACELL_INDEX_PER_CELL])
    set_vector!(daf, "cell", "projected_block", block_name_per_cell)
    set_vector!(daf, "cell", "block.closest_by_pertinent_markers", block_name_per_cell)
    set_vector!(daf, "cell", "is_deviant", fill(false, N_CELLS))
    set_vector!(daf, "cell", "is_base_outlier", is_base_outlier_per_cell)
    return nothing
end

# Add the `type` axis, with the types of the cells, metacells and blocks (alternating by metacell).
Base.@nospecializeinfer function add_types!(@nospecialize(daf::DafWriter))::Nothing
    add_axis!(daf, "type", TYPE_NAMES)
    type_per_metacell = alternating_types(N_METACELLS)
    set_vector!(daf, "metacell", "type", type_per_metacell)
    set_vector!(daf, "cell", "type", type_per_metacell[METACELL_INDEX_PER_CELL])
    if has_axis(daf, "block")
        set_vector!(daf, "block", "type", alternating_types(N_BLOCKS))
    end
    return nothing
end

end  # module
