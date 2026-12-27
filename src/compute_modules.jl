"""
.
Group genes in each environment to modules, each associated with some anchor gene.
"""
module ComputeModules

export compute_blocks_modules!

using Base.Threads
using Clustering
using DataAxesFormats
using TanayLabUtilities
using Random
using SparseArrays
using StatsBase
using Serialization

using ..AnalyzeCells
using ..Contracts

import ..Contracts.require_sparse_matrix
import ..AnalyzeCells.add_cell_UMIs_per_position!
import ..AnalyzeCells.batch_cells_of_blocks!
import ..AnalyzeCells.ColumnEntriesPool
import ..AnalyzeCells.items_per_batch_by_bytes
import ..AnalyzeCells.sweep_column_entries_into_pool!
import Random.default_rng
import SparseArrays.AbstractSparseMatrixCSC

# Needed because of JET:
import Metacells.Contracts.block_axis
import Metacells.Contracts.cell_axis
import Metacells.Contracts.gene_axis
import Metacells.Contracts.matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block
import Metacells.Contracts.matrix_of_is_environment_distinct_per_gene_per_block
import Metacells.Contracts.matrix_of_is_environment_marker_per_gene_per_block
import Metacells.Contracts.matrix_of_is_found_per_module_per_block
import Metacells.Contracts.matrix_of_is_in_environment_per_metacell_per_block
import Metacells.Contracts.matrix_of_log_linear_fraction_per_gene_per_metacell
import Metacells.Contracts.matrix_of_module_per_gene_per_block
import Metacells.Contracts.matrix_of_module_status_per_gene_per_block
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_cell
import Metacells.Contracts.metacell_axis
import Metacells.Contracts.module_axis
import Metacells.Contracts.vector_of_anchor_per_module
import Metacells.Contracts.vector_of_block_per_metacell
import Metacells.Contracts.vector_of_is_lateral_per_gene
import Metacells.Contracts.vector_of_is_skeleton_per_gene
import Metacells.Contracts.vector_of_metacell_per_cell

# The indices of the local genes of a block of a batch, a view of their place in one buffer for all the batch's blocks.
const LocalGenesView = SubArray{UInt32, 1, Vector{UInt32}, Tuple{UnitRange{Int}}, true}

# Reusable masks over a block's local genes, for the per-cluster membership tests. The `is_selected` mask serves the
# lateral-ish and the skeleton tests, which are never needed at the same time.
struct ClusterMasks
    is_in_cluster_per_local_gene::Vector{Bool}
    is_selected_in_cluster_per_local_gene::Vector{Bool}
    is_pertinent_in_cluster_per_local_gene::Vector{Bool}
    is_correlated_pertinent_in_cluster_per_local_gene::Vector{Bool}
    is_uncorrelated_pertinent_in_cluster_per_local_gene::Vector{Bool}
end

function ClusterMasks(; n_genes::Integer)
    return ClusterMasks(
        Vector{Bool}(undef, n_genes),
        Vector{Bool}(undef, n_genes),
        Vector{Bool}(undef, n_genes),
        Vector{Bool}(undef, n_genes),
        Vector{Bool}(undef, n_genes),
    )
end

"""
    compute_blocks_modules!(
        daf::DafWriter;
        max_clusters::Integer = 24,
        min_member_correlation::AbstractFloat = 0.5,
        min_orphan_correlation::AbstractFloat = 0.6,
        min_strong_UMIs::Integer = 8,
        min_strong_cells::Integer = 12,
        kmeans_rounds::Integer = function_default(kmeans_in_rounds, :rounds),
        module_status::Bool = false,
        rng::AbstractRNG = default_rng(),
        overwrite::Bool = false,
    )::Nothing

Compute and set [`vector_of_anchor_per_module`](@ref), [`matrix_of_is_found_per_module_per_block`](@ref),
[`matrix_of_module_per_gene_per_block`](@ref), and (if `module_status` is specified),
[`matrix_of_module_status_per_gene_per_block`](@ref). To do this, for each environment:

 1. We cluster all the environment lateral marker genes into `max_clusters` using K-means of the normalized
    gene expression levels (z-score using the mean and standard deviation in the environment).
 2. We similarly cluster all the non-lateral genes which are correlated with a skeleton in the environment.
 3. We identify as lateral-ish any of these genes which are more correlated to a center of some lateral cluster than to
    the center of their own cluster. Such a gene is spared (stays in its cluster) if it is a skeleton or is distinct in
    the environment.
 4. We then only keep in each cluster the non-lateral-ish genes whose correlation with the center of the cluster is at
    least `min_member_correlation`. Some clusters may be dissolved as a result.
 5. We pick an anchor for each cluster - the skeleton gene closest to its center (if any).
 6. We look at the UMIs of each cluster in each of the block's own cells (not the environment's cells), and take the
    `min_strong_cells`-th largest. If the weakest cluster does not have at least `min_strong_UMIs` there, we dissolve
    it. Each block must have at least `min_strong_cells` cells.
 7. If any gene became unclustered above, and it has a correlation of at least `min_orphan_correlation` with
    any of the anchor genes, we add it to that anchor gene's cluster.
"""
@logged :mcs_ops @computation Contract(
    axes = [
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
        gene_axis(RequiredInput),
        module_axis(CreatedOutput),
    ],
    data = [
        vector_of_is_lateral_per_gene(RequiredInput),
        vector_of_is_skeleton_per_gene(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_is_in_environment_per_metacell_per_block(RequiredInput),
        matrix_of_is_environment_marker_per_gene_per_block(RequiredInput),
        matrix_of_is_environment_distinct_per_gene_per_block(RequiredInput),
        matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block(RequiredInput),
        matrix_of_log_linear_fraction_per_gene_per_metacell(RequiredInput),
        vector_of_anchor_per_module(CreatedOutput),
        matrix_of_is_found_per_module_per_block(CreatedOutput),
        matrix_of_module_per_gene_per_block(CreatedOutput),
        matrix_of_module_status_per_gene_per_block(OptionalOutput),
    ],
) function compute_blocks_modules!(
    daf::DafWriter;
    max_clusters::Integer = 24,
    min_member_correlation::AbstractFloat = 0.5,
    min_orphan_correlation::AbstractFloat = 0.6,
    min_strong_UMIs::Integer = 8,
    min_strong_cells::Integer = 12,
    kmeans_rounds::Integer = function_default(kmeans_in_rounds, :rounds),
    module_status::Bool = false,
    rng::AbstractRNG = default_rng(),
    overwrite::Bool = false,
)::Nothing
    @assert 0 <= min_member_correlation <= min_orphan_correlation <= 1
    @assert min_strong_UMIs >= 0
    @assert min_strong_cells > 0

    n_blocks = axis_length(daf, "block")
    n_cells = axis_length(daf, "cell")
    n_genes = axis_length(daf, "gene")

    stored_name_per_block = axis_vector(daf, "block")
    stored_name_per_gene = axis_vector(daf, "gene")

    stored_UMIs_per_gene_per_cell = get_matrix(daf, "gene", "cell", "UMIs")
    stored_is_lateral_per_gene = get_vector(daf, "gene", "is_lateral")
    stored_is_skeleton_per_gene = get_vector(daf, "gene", "is_skeleton")
    stored_is_in_environment_per_metacell_per_block = get_matrix(daf, "metacell", "block", "is_in_environment")
    stored_is_environment_marker_per_gene_per_block = get_matrix(daf, "gene", "block", "is_environment_marker")
    stored_is_correlated_with_skeletons_in_environment_per_gene_per_block =
        get_matrix(daf, "gene", "block", "is_correlated_with_skeleton_in_environment")
    stored_is_environment_distinct_per_gene_per_block = get_matrix(daf, "gene", "block", "is_environment_distinct")
    stored_block_index_per_cell = get_query(daf, "@ cell : metacell ?? 0 : block : index")
    stored_log_fraction_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "log_linear_fraction")

    @barrier daf::DafWriter begin
        require_sparse_matrix(daf, "gene", "cell", "UMIs", stored_UMIs_per_gene_per_cell.array)
        name_per_block = stored_name_per_block
        name_per_gene = stored_name_per_gene
        # The cell UMIs are read one column at a time, in storage order, so all of them are never held.
        UMIs_per_gene_per_cell = canonical_array(stored_UMIs_per_gene_per_cell.array)
        @assert UMIs_per_gene_per_cell isa AbstractSparseMatrixCSC
        is_lateral_per_gene = plain_array(densify(stored_is_lateral_per_gene))
        is_skeleton_per_gene = plain_array(stored_is_skeleton_per_gene)
        is_in_environment_per_metacell_per_block = plain_array(stored_is_in_environment_per_metacell_per_block)
        is_environment_marker_per_gene_per_block = plain_array(stored_is_environment_marker_per_gene_per_block)
        is_correlated_with_skeletons_in_environment_per_gene_per_block =
            plain_array(stored_is_correlated_with_skeletons_in_environment_per_gene_per_block)
        is_environment_distinct_per_gene_per_block = plain_array(stored_is_environment_distinct_per_gene_per_block)
        log_fraction_per_metacell_per_gene = plain_array(stored_log_fraction_per_metacell_per_gene)
        cell_indices_per_block = collect_group_members(stored_block_index_per_cell.array; n_groups = n_blocks)

        genes_indices_of_anchor_index_per_block = Vector{Dict{Int, Vector{Int}}}(undef, n_blocks)

        module_status_per_gene_per_block = module_status ? fill("", n_genes, n_blocks) : nothing

        # Per-block work dominates on the environment metacells (k-means + correlations); weight blocks
        # heaviest-first.
        n_environment_metacells_per_block = vec(sum(is_in_environment_per_metacell_per_block; dims = 1))

        # Reusable per-worker K-means buffers (a swap pair each), sized to the per-block maxima, so the per-block gene
        # clustering runs allocation-free instead of the allocating `Clustering.kmeans` fallback. The clustered points
        # are the block's lateral-environment-marker genes or local genes (over the environment metacell dimensions).
        max_n_environment_metacells = maximum(n_environment_metacells_per_block)
        n_lateral_environment_marker_genes_per_block =
            vec(sum(is_environment_marker_per_gene_per_block .& is_lateral_per_gene; dims = 1))
        n_local_genes_per_block =
            vec(sum(is_correlated_with_skeletons_in_environment_per_gene_per_block .& .!is_lateral_per_gene; dims = 1))
        max_n_kmeans_gene_points =
            max(maximum(n_lateral_environment_marker_genes_per_block), maximum(n_local_genes_per_block))
        # Each block's k-means runs serially, so the buffers prune the assignments.
        kmeans_buffers_per_worker = Tuple{KMeansBuffers{Float32}, KMeansBuffers{Float32}}[
            (
                KMeansBuffers{Float32}(;
                    n_dims = max_n_environment_metacells,
                    max_k = max_clusters,
                    n_points = max_n_kmeans_gene_points,
                    pruning = true,
                ),
                KMeansBuffers{Float32}(;
                    n_dims = max_n_environment_metacells,
                    max_k = max_clusters,
                    n_points = max_n_kmeans_gene_points,
                    pruning = true,
                ),
            ) for _ in 1:max_worker_id(n_blocks)
        ]

        # Reusable per-worker scratch for the rest of the per-block work, sized to the same per-block maxima. The
        # z-scores are used first for the block's lateral environment marker genes and then for its local genes; the
        # two are never needed at the same time.
        cluster_masks_per_worker =
            ClusterMasks[ClusterMasks(; n_genes = max_n_kmeans_gene_points) for _ in 1:max_worker_id(n_blocks)]
        is_selected_per_gene_per_worker = Vector{Bool}[Vector{Bool}(undef, n_genes) for _ in 1:max_worker_id(n_blocks)]
        correlation_per_max_gene_per_worker =
            undef_vectors_per_worker(Float32, max(max_n_kmeans_gene_points, max_clusters), max_worker_id(n_blocks))
        lateral_cluster_per_gene_per_worker =
            Vector{UInt32}[Vector{UInt32}(undef, n_genes) for _ in 1:max_worker_id(n_blocks)]
        active_position_per_local_gene_per_worker =
            Vector{Int}[zeros(Int, maximum(n_local_genes_per_block)) for _ in 1:max_worker_id(n_blocks)]
        strongest_UMIs_per_strong_cell_per_max_cluster_per_worker =
            Matrix{UInt32}[Matrix{UInt32}(undef, min_strong_cells, max_clusters) for _ in 1:max_worker_id(n_blocks)]
        UMIs_per_max_cluster_per_worker = undef_vectors_per_worker(UInt32, max_clusters, max_worker_id(n_blocks))
        strong_UMIs_per_max_cluster_per_worker = undef_vectors_per_worker(UInt32, max_clusters, max_worker_id(n_blocks))
        active_position_per_max_cluster_per_worker =
            undef_vectors_per_worker(Int, max_clusters, max_worker_id(n_blocks))
        cluster_index_per_max_active_position_per_worker =
            undef_vectors_per_worker(UInt32, max_clusters, max_worker_id(n_blocks))
        environment_metacell_index_per_max_position_per_worker =
            undef_vectors_per_worker(Int, max_n_environment_metacells, max_worker_id(n_blocks))
        z_score_per_max_environment_metacell_per_max_gene_per_worker = Matrix{Float32}[
            Matrix{Float32}(undef, max_n_environment_metacells, max_n_kmeans_gene_points) for
            _ in 1:max_worker_id(n_blocks)
        ]

        # The blocks are done in batches, whose cells' entries of their blocks' local genes fit the memory of a sweep.
        # Each block gets the generator it would get in one loop over all of them.
        loop_seed = new_loop_seed(nothing, rng)
        n_cells_per_block = length.(cell_indices_per_block)
        n_stored_per_block = Vector{Int}(undef, n_blocks)
        max_column_entries_per_block = Vector{Int}(undef, n_blocks)
        parallel_loop_wo_rng(1:n_blocks; name = "compute_blocks_modules.stored_entries") do block_index
            n_stored = 0
            max_column_entries = 0
            for cell_index in cell_indices_per_block[block_index]
                n_column_entries = length(nzrange(UMIs_per_gene_per_cell, cell_index))
                n_stored += n_column_entries
                max_column_entries = max(max_column_entries, n_column_entries)
            end
            n_stored_per_block[block_index] = n_stored
            max_column_entries_per_block[block_index] = max_column_entries
            return nothing
        end
        bytes_per_block =
            n_stored_per_block .* (sizeof(UInt32) + sizeof(eltype(UMIs_per_gene_per_cell))) .+
            n_cells_per_block .* (sizeof(UInt32) + sizeof(Int) + sizeof(UInt32)) .+
            n_local_genes_per_block .* sizeof(Int)
        block_indices_per_batch = items_per_batch_by_bytes(bytes_per_block)
        max_n_batch_cells =
            maximum(batch_block_indices -> sum(view(n_cells_per_block, batch_block_indices)), block_indices_per_batch)
        pool = ColumnEntriesPool{eltype(UMIs_per_gene_per_cell)}(;
            n_columns = max_n_batch_cells,
            n_stored_entries = maximum(
                batch_block_indices -> sum(view(n_stored_per_block, batch_block_indices)),
                block_indices_per_batch,
            ),
            max_column_entries = maximum(max_column_entries_per_block),
            n_workers = max_worker_id(max_n_batch_cells),
        )
        batch_cell_position_per_cell = zeros(UInt32, n_cells)

        # The local genes of each batch block are at most its non-lateral genes correlated with a skeleton in its
        # environment, so they fit their place in one buffer.
        @assert n_genes <= typemax(UInt32)
        local_gene_index_per_position = Vector{UInt32}(
            undef,
            maximum(
                batch_block_indices -> sum(view(n_local_genes_per_block, batch_block_indices)),
                block_indices_per_batch,
            ),
        )

        # The place of each batch block's local genes in the buffer, and the view of them there, for the largest batch.
        # They are filled in place for each batch, so the loop's closures don't capture variables it assigns.
        max_n_batch_blocks = maximum(length, block_indices_per_batch)
        first_local_gene_position_per_max_batch_block = Vector{Int}(undef, max_n_batch_blocks)
        indices_of_local_genes_per_max_batch_block = Vector{LocalGenesView}(undef, max_n_batch_blocks)

        for batch_block_indices in block_indices_per_batch
            next_local_gene_position = 1
            for (batch_position, block_index) in enumerate(batch_block_indices)
                first_local_gene_position_per_max_batch_block[batch_position] = next_local_gene_position
                next_local_gene_position += n_local_genes_per_block[block_index]
            end
            parallel_loop_wo_rng(
                1:length(batch_block_indices);
                name = "compute_blocks_modules.local_genes",
            ) do batch_position
                block_index = batch_block_indices[batch_position]
                worker_id = current_worker_id(batch_position, length(batch_block_indices))
                is_selected_per_gene = is_selected_per_gene_per_worker[worker_id]
                @views fill_is_selected_per_gene!(
                    is_selected_per_gene,
                    is_correlated_with_skeletons_in_environment_per_gene_per_block[:, block_index],
                    is_lateral_per_gene;
                    is_lateral = false,
                )
                @views indices_of_environment_metacells = fill_metacell_indices!(
                    environment_metacell_index_per_max_position_per_worker[worker_id],
                    is_in_environment_per_metacell_per_block[:, block_index],
                )
                unselect_constant_genes!(
                    is_selected_per_gene,
                    log_fraction_per_metacell_per_gene,
                    indices_of_environment_metacells,
                )
                first_local_gene_position = first_local_gene_position_per_max_batch_block[batch_position]
                n_local_genes = 0
                for gene_index in 1:n_genes
                    if is_selected_per_gene[gene_index]
                        local_gene_index_per_position[first_local_gene_position + n_local_genes] = gene_index
                        n_local_genes += 1
                    end
                end
                @assert n_local_genes <= n_local_genes_per_block[block_index]
                indices_of_local_genes_per_max_batch_block[batch_position] =
                    view(local_gene_index_per_position, range(first_local_gene_position; length = n_local_genes))
                return nothing
            end

            # One sweep over the batch cells keeps each cell's entries of its block's local genes.
            indices_of_batch_cells, batch_block_position_per_batch_cell =
                batch_cells_of_blocks!(batch_cell_position_per_cell, view(cell_indices_per_block, batch_block_indices))
            sweep_column_entries_into_pool!(
                pool,
                UMIs_per_gene_per_cell;
                columns = indices_of_batch_cells,
                row_set_per_column_position = batch_block_position_per_batch_cell,
                rows_per_row_set = view(indices_of_local_genes_per_max_batch_block, 1:length(batch_block_indices)),
                name = "compute_blocks_modules.local_genes_UMIs",
            ) do _, _, _
                return nothing
            end

            parallel_loop_with_rng(
                batch_block_indices;
                seed = loop_seed,
                rng,
                weights = view(n_environment_metacells_per_block, batch_block_indices),
                nesting = true,
                progress = DebugProgress(
                    sum(view(n_environment_metacells_per_block, batch_block_indices));
                    group = :mcs_loops,
                    desc = "compute_blocks_modules",
                ),
            ) do block_index, rng
                batch_position = block_index - first(batch_block_indices) + 1
                worker_id = current_worker_id(batch_position, length(batch_block_indices))
                if module_status_per_gene_per_block === nothing
                    module_status_per_gene = nothing
                else
                    @views module_status_per_gene = module_status_per_gene_per_block[:, block_index]
                end
                z_score_per_max_environment_metacell_per_max_gene =
                    z_score_per_max_environment_metacell_per_max_gene_per_worker[worker_id]
                strongest_UMIs_per_strong_cell_per_max_cluster =
                    strongest_UMIs_per_strong_cell_per_max_cluster_per_worker[worker_id]
                genes_indices_of_anchor_index_per_block[block_index] = compute_block_modules!(;
                    block_index,
                    name_per_gene,
                    name_per_block,
                    max_clusters,
                    min_member_correlation,
                    min_orphan_correlation,
                    min_strong_UMIs,
                    min_strong_cells,
                    kmeans_rounds,
                    kmeans_buffers = kmeans_buffers_per_worker[worker_id],
                    cluster_masks = cluster_masks_per_worker[worker_id],
                    is_selected_per_gene = is_selected_per_gene_per_worker[worker_id],
                    correlation_per_max_gene = correlation_per_max_gene_per_worker[worker_id],
                    lateral_cluster_per_gene = lateral_cluster_per_gene_per_worker[worker_id],
                    active_position_per_local_gene = active_position_per_local_gene_per_worker[worker_id],
                    strongest_UMIs_per_strong_cell_per_max_cluster,
                    UMIs_per_max_cluster = UMIs_per_max_cluster_per_worker[worker_id],
                    strong_UMIs_per_max_cluster = strong_UMIs_per_max_cluster_per_worker[worker_id],
                    active_position_per_max_cluster = active_position_per_max_cluster_per_worker[worker_id],
                    cluster_index_per_max_active_position = cluster_index_per_max_active_position_per_worker[worker_id],
                    z_score_per_max_environment_metacell_per_max_gene,
                    rng,
                    module_status_per_gene,
                    is_lateral_per_gene,
                    is_skeleton_per_gene,
                    is_in_environment_per_metacell_per_block,
                    is_environment_marker_per_gene_per_block,
                    is_environment_distinct_per_gene_per_block,
                    log_fraction_per_metacell_per_gene,
                    indices_of_local_genes = indices_of_local_genes_per_max_batch_block[batch_position],
                    block_cell_indices = cell_indices_per_block[block_index],
                    pool,
                    batch_cell_position_per_cell,
                )
                return nothing
            end

            batch_cell_position_per_cell[indices_of_batch_cells] .= 0
        end

        is_anchor_per_gene = zeros(Bool, n_genes)
        for genes_indices_of_anchor_index in genes_indices_of_anchor_index_per_block
            for gene_index in keys(genes_indices_of_anchor_index)
                is_anchor_per_gene[gene_index] = true
            end
        end

        anchor_index_per_module = findall(is_anchor_per_gene)
        anchor_per_module = name_per_gene[anchor_index_per_module]
        name_per_module = anchor_per_module .* ".MOD"
        n_modules = length(name_per_module)

        add_axis!(daf, "module", name_per_module; overwrite)
        set_vector!(daf, "module", "gene.anchor", anchor_per_module; overwrite)

        is_found_per_module_per_block = zeros(Bool, n_modules, n_blocks)
        module_per_gene_per_block = fill("", n_genes, n_blocks)

        for (block_index, genes_indices_of_anchor_index) in enumerate(genes_indices_of_anchor_index_per_block)
            block_name = name_per_block[block_index]
            for (module_index, anchor_index) in enumerate(anchor_index_per_module)
                genes_indices_of_anchor = get(genes_indices_of_anchor_index, anchor_index, nothing)
                if genes_indices_of_anchor !== nothing
                    module_name = name_per_module[module_index]
                    module_per_gene_per_block[genes_indices_of_anchor, block_index] .= module_name
                    is_found_per_module_per_block[module_index, block_index] = true
                    @debug (
                        "Block: $(block_name) anchor: $(name_per_gene[anchor_index]) genes: [" *
                        " $(join(sort(name_per_gene[genes_indices_of_anchor]), ", ")) ]"
                    ) _group = :mcs_details
                end
            end
            @assert any(@view is_found_per_module_per_block[:, block_index])
        end

        set_matrix!(daf, "module", "block", "is_found", bestify(is_found_per_module_per_block); overwrite)
        set_matrix!(daf, "gene", "block", "module", module_per_gene_per_block; overwrite)
        if module_status_per_gene_per_block !== nothing
            set_matrix!(daf, "gene", "block", "module_status", module_status_per_gene_per_block; overwrite)
        end
    end

    return nothing
end

function compute_block_modules!(;
    block_index::Integer,
    name_per_gene::AbstractVector{<:AbstractString},
    name_per_block::AbstractVector{<:AbstractString},
    max_clusters::Integer,
    min_member_correlation::AbstractFloat,
    min_orphan_correlation::AbstractFloat,
    min_strong_UMIs::Integer,
    min_strong_cells::Integer,
    kmeans_rounds::Integer,
    kmeans_buffers::Tuple{KMeansBuffers, KMeansBuffers},
    cluster_masks::ClusterMasks,
    is_selected_per_gene::AbstractVector{Bool},
    correlation_per_max_gene::AbstractVector{Float32},
    lateral_cluster_per_gene::AbstractVector{UInt32},
    active_position_per_local_gene::AbstractVector{<:Integer},
    strongest_UMIs_per_strong_cell_per_max_cluster::AbstractMatrix{UInt32},
    UMIs_per_max_cluster::AbstractVector{UInt32},
    strong_UMIs_per_max_cluster::AbstractVector{UInt32},
    active_position_per_max_cluster::AbstractVector{<:Integer},
    cluster_index_per_max_active_position::AbstractVector{UInt32},
    z_score_per_max_environment_metacell_per_max_gene::AbstractMatrix{<:AbstractFloat},
    rng::AbstractRNG,
    module_status_per_gene::Maybe{AbstractVector{<:AbstractString}},
    is_lateral_per_gene::Union{AbstractVector{Bool}, BitVector},
    is_skeleton_per_gene::Union{AbstractVector{Bool}, BitVector},
    is_in_environment_per_metacell_per_block::Union{AbstractMatrix{Bool}, BitMatrix},
    is_environment_marker_per_gene_per_block::Union{AbstractMatrix{Bool}, BitMatrix},
    is_environment_distinct_per_gene_per_block::Union{AbstractMatrix{Bool}, BitMatrix},
    log_fraction_per_metacell_per_gene::AbstractMatrix{<:AbstractFloat},
    indices_of_local_genes::AbstractVector{<:Integer},
    block_cell_indices::AbstractVector{<:Integer},
    pool::ColumnEntriesPool,
    batch_cell_position_per_cell::AbstractVector{<:Integer},
)::Dict{Int, Vector{Int}}
    @assert length(block_cell_indices) >= min_strong_cells (
        "the block: $(name_per_block[block_index]) has fewer than $(min_strong_cells) cells"
    )
    fill!(lateral_cluster_per_gene, 0)

    @views is_in_environment_per_metacell = is_in_environment_per_metacell_per_block[:, block_index]
    indices_of_environment_metacells = findall(is_in_environment_per_metacell)

    z_score_per_environment_metacell_per_lateral_cluster = flame_timed("lateral_clusters") do
        @views is_environment_marker_per_gene = is_environment_marker_per_gene_per_block[:, block_index]
        @assert any(is_environment_marker_per_gene)
        fill_is_selected_per_gene!(
            is_selected_per_gene,
            is_environment_marker_per_gene,
            is_lateral_per_gene;
            is_lateral = true,
        )
        unselect_constant_genes!(
            is_selected_per_gene,
            log_fraction_per_metacell_per_gene,
            indices_of_environment_metacells,
        )
        indices_of_lateral_environment_markers = findall(is_selected_per_gene)
        n_lateral_environment_marker_genes = length(indices_of_lateral_environment_markers)
        if n_lateral_environment_marker_genes == 0
            block_name = name_per_block[block_index]
            @warn "no lateral environment markers for block $(block_name); not ruling out gene clusters as lateral"
            return Matrix{Float32}(undef, length(indices_of_environment_metacells), 0)
        end

        @views z_score_per_environment_metacell_per_lateral_environment_marker_gene =
            z_score_per_max_environment_metacell_per_max_gene[
                1:length(indices_of_environment_metacells),
                1:n_lateral_environment_marker_genes,
            ]
        fill_z_score_per_metacell_per_gene!(
            z_score_per_environment_metacell_per_lateral_environment_marker_gene,
            log_fraction_per_metacell_per_gene,
            indices_of_environment_metacells,
            indices_of_lateral_environment_markers,
        )

        kmeans_results = flame_timed("kmeans_in_rounds") do
            return kmeans_in_rounds(
                z_score_per_environment_metacell_per_lateral_environment_marker_gene,
                min(n_lateral_environment_marker_genes, max_clusters);
                buffers = kmeans_buffers,
                rounds = kmeans_rounds,
                rng,
            )
        end

        lateral_cluster_per_lateral_environment_marker = kmeans_results.assignments
        @barrier begin
            lateral_cluster_per_gene[indices_of_lateral_environment_markers] .=
                lateral_cluster_per_lateral_environment_marker
        end

        # The buffered k-means result aliases the reusable `kmeans_buffers`, which the local-gene k-means below
        # overwrites; copy the lateral cluster centers so they survive for the lateral-ish detection later.
        return Matrix(kmeans_results.centers)
    end

    n_local_genes = length(indices_of_local_genes)

    is_skeleton_per_local_gene = is_skeleton_per_gene[indices_of_local_genes]

    @views z_score_per_environment_metacell_per_local_gene =
        z_score_per_max_environment_metacell_per_max_gene[1:length(indices_of_environment_metacells), 1:n_local_genes]

    cluster_index_per_local_gene, z_score_per_environment_metacell_per_cluster = flame_timed("local_clusters") do
        fill_z_score_per_metacell_per_gene!(
            z_score_per_environment_metacell_per_local_gene,
            log_fraction_per_metacell_per_gene,
            indices_of_environment_metacells,
            indices_of_local_genes,
        )

        kmeans_results = flame_timed("kmeans_in_rounds") do
            return kmeans_in_rounds(
                z_score_per_environment_metacell_per_local_gene,
                min(n_local_genes, max_clusters);
                buffers = kmeans_buffers,
                rounds = kmeans_rounds,
                rng,
            )
        end

        @assert_vector(kmeans_results.assignments, n_local_genes)
        if module_status_per_gene !== nothing
            module_status_per_gene[indices_of_local_genes] .= "cluster(" .* string.(kmeans_results.assignments) .* ")"
        end
        return (kmeans_results.assignments, kmeans_results.centers)
    end

    is_lateral_ish_per_local_gene = zeros(Bool, n_local_genes)

    flame_timed("identify_lateral_ish_genes") do
        is_environment_distinct_per_local_gene =
            is_environment_distinct_per_gene_per_block[indices_of_local_genes, block_index]

        n_lateral_clusters = size(z_score_per_environment_metacell_per_lateral_cluster, 2)

        for local_gene_position in 1:n_local_genes
            @views z_score_per_environment_metacell_of_local_gene =
                z_score_per_environment_metacell_per_local_gene[:, local_gene_position]
            cluster_index = cluster_index_per_local_gene[local_gene_position]
            @views cluster_log_fraction_per_environment_metacell =
                z_score_per_environment_metacell_per_cluster[:, cluster_index]
            cluster_correlation = zero_cor_between_vectors(
                z_score_per_environment_metacell_of_local_gene,
                cluster_log_fraction_per_environment_metacell,
            )
            qualifier = ""
            if is_environment_distinct_per_local_gene[local_gene_position]
                qualifier *= ",distinct"
            end
            if is_skeleton_per_local_gene[local_gene_position]
                qualifier *= ",skeleton"
            end
            if n_lateral_clusters > 0
                correlation_per_lateral_cluster = zero_cor_between_vector_and_matrix_columns(
                    z_score_per_environment_metacell_of_local_gene,
                    z_score_per_environment_metacell_per_lateral_cluster;
                    result = view(correlation_per_max_gene, 1:n_lateral_clusters),
                )
                lateral_cluster_index = argmax(correlation_per_lateral_cluster)  # NOJET
                lateral_correlation = correlation_per_lateral_cluster[lateral_cluster_index]
                if lateral_correlation > cluster_correlation
                    if isempty(qualifier)  # UNTESTED
                        is_lateral_ish_per_local_gene[local_gene_position] = true  # UNTESTED
                    else
                        qualifier *= ",spared"  # UNTESTED
                    end
                end
            end
            if module_status_per_gene !== nothing
                module_status_per_gene[indices_of_local_genes[local_gene_position]] *= qualifier
            end
        end

        if module_status_per_gene !== nothing
            module_status_per_gene[indices_of_local_genes[is_lateral_ish_per_local_gene]] .*= ",lateral_ish"
        end

        return nothing
    end

    n_clusters = (@barrier begin
        size(z_score_per_environment_metacell_per_cluster, 2)
    end)::Int
    @assert 0 < n_clusters <= max_clusters
    anchor_local_position_per_cluster = fill(UInt32(0), n_clusters)
    cluster_index_of_anchor_local_position = Dict{UInt32, UInt32}()

    flame_timed("correlated_pertinent_gene_modules") do
        @views is_in_cluster_per_local_gene = cluster_masks.is_in_cluster_per_local_gene[1:n_local_genes]
        @views is_selected_in_cluster_per_local_gene =
            cluster_masks.is_selected_in_cluster_per_local_gene[1:n_local_genes]
        @views is_pertinent_in_cluster_per_local_gene =
            cluster_masks.is_pertinent_in_cluster_per_local_gene[1:n_local_genes]
        @views is_correlated_pertinent_in_cluster_per_local_gene =
            cluster_masks.is_correlated_pertinent_in_cluster_per_local_gene[1:n_local_genes]
        @views is_uncorrelated_pertinent_in_cluster_per_local_gene =
            cluster_masks.is_uncorrelated_pertinent_in_cluster_per_local_gene[1:n_local_genes]

        for cluster_index in 1:n_clusters
            @views z_score_per_environment_metacell_of_cluster =
                z_score_per_environment_metacell_per_cluster[:, cluster_index]
            is_in_cluster_per_local_gene .= cluster_index_per_local_gene .== cluster_index
            n_cluster_genes = sum(is_in_cluster_per_local_gene)
            if n_cluster_genes == 0
                # K-means returned a center with no assigned genes; nothing to do for this cluster.
                continue  # UNTESTED
            end
            is_selected_in_cluster_per_local_gene .= is_in_cluster_per_local_gene .& is_lateral_ish_per_local_gene

            cluster_index_per_local_gene[is_selected_in_cluster_per_local_gene] .= -1
            is_pertinent_in_cluster_per_local_gene .= is_in_cluster_per_local_gene .& .!is_lateral_ish_per_local_gene
            n_pertinent_in_cluster_local_genes = sum(is_pertinent_in_cluster_per_local_gene)

            is_selected_in_cluster_per_local_gene .= is_in_cluster_per_local_gene .& is_skeleton_per_local_gene
            local_positions_of_skeletons_in_cluster = findall(is_selected_in_cluster_per_local_gene)
            n_cluster_skeletons = length(local_positions_of_skeletons_in_cluster)

            if n_cluster_skeletons == 0
                cluster_index_per_local_gene[is_pertinent_in_cluster_per_local_gene] .= 0
                if module_status_per_gene !== nothing
                    orphan_gene_indices = indices_of_local_genes[is_pertinent_in_cluster_per_local_gene]  # UNTESTED
                    module_status_per_gene[orphan_gene_indices] .*= ",orphan_cluster"  # UNTESTED
                end
                continue
            end

            @views z_score_per_environment_metacell_per_pertinent_local_gene =
                z_score_per_environment_metacell_per_local_gene[:, is_pertinent_in_cluster_per_local_gene]
            correlation_with_cluster_per_pertinent_local_gene = zero_cor_between_vector_and_matrix_columns(
                z_score_per_environment_metacell_of_cluster,
                z_score_per_environment_metacell_per_pertinent_local_gene;
                result = view(correlation_per_max_gene, 1:n_pertinent_in_cluster_local_genes),
            )
            @assert_vector(correlation_with_cluster_per_pertinent_local_gene, n_pertinent_in_cluster_local_genes)

            is_correlated_pertinent_in_cluster_per_local_gene .= false
            is_correlated_pertinent_in_cluster_per_local_gene[is_pertinent_in_cluster_per_local_gene] .=
                correlation_with_cluster_per_pertinent_local_gene .>= min_member_correlation

            is_uncorrelated_pertinent_in_cluster_per_local_gene .=
                is_pertinent_in_cluster_per_local_gene .& .!is_correlated_pertinent_in_cluster_per_local_gene
            cluster_index_per_local_gene[is_uncorrelated_pertinent_in_cluster_per_local_gene] .= 0

            n_correlated_pertinent_local_genes = sum(is_correlated_pertinent_in_cluster_per_local_gene)
            n_uncorrelated_pertinent_cluster_genes = sum(is_uncorrelated_pertinent_in_cluster_per_local_gene)

            @assert n_correlated_pertinent_local_genes == count(==(cluster_index), cluster_index_per_local_gene)
            if n_correlated_pertinent_local_genes == 0
                if module_status_per_gene !== nothing  # UNTESTED
                    uncorrelated_gene_indices =  # UNTESTED
                        indices_of_local_genes[is_uncorrelated_pertinent_in_cluster_per_local_gene]
                    uncorrelated_status = ",uncorrelated_gene,uncorrelated_cluster"  # UNTESTED
                    module_status_per_gene[uncorrelated_gene_indices] .*= uncorrelated_status  # UNTESTED
                end
                if n_uncorrelated_pertinent_cluster_genes == 0  # UNTESTED
                    reason = "all-lateral"  # UNTESTED
                else
                    reason = "all-uncorrelated"  # UNTESTED
                end
                continue  # UNTESTED
            end

            if module_status_per_gene !== nothing
                uncorrelated_gene_indices = indices_of_local_genes[is_uncorrelated_pertinent_in_cluster_per_local_gene]
                module_status_per_gene[uncorrelated_gene_indices] .*= ",uncorrelated_gene"
            end

            if n_cluster_skeletons == 1
                anchor_local_position = local_positions_of_skeletons_in_cluster[1]

            else
                anchor_local_position = local_positions_of_skeletons_in_cluster[closest_column_position(  # UNTESTED
                    z_score_per_environment_metacell_of_cluster,
                    z_score_per_environment_metacell_per_local_gene,
                    local_positions_of_skeletons_in_cluster,
                )]
            end

            if module_status_per_gene !== nothing
                anchor_name = name_per_gene[indices_of_local_genes[anchor_local_position]]
                correlated_gene_indices = indices_of_local_genes[is_correlated_pertinent_in_cluster_per_local_gene]
                module_status_per_gene[correlated_gene_indices] .*= ",anchor($(anchor_name))"
            end

            anchor_local_position_per_cluster[cluster_index] = anchor_local_position
            cluster_index_of_anchor_local_position[anchor_local_position] = cluster_index
        end

        @assert length(cluster_index_of_anchor_local_position) > 0
    end

    flame_timed("migrate_between_gene_modules") do
        # A cluster's strong UMIs change only when genes join it. Dropping the weakest cluster leaves the rest as is.
        are_strong_UMIs_stale = true
        while true
            local_positions_of_anchors = collect(keys(cluster_index_of_anchor_local_position))
            cluster_indices_of_anchors = UInt32[
                cluster_index_of_anchor_local_position[anchor_local_position] for
                anchor_local_position in local_positions_of_anchors
            ]
            @views z_score_per_environment_metacell_per_anchor =
                z_score_per_environment_metacell_per_cluster[:, cluster_indices_of_anchors]

            for local_gene_index in 1:n_local_genes
                if cluster_index_per_local_gene[local_gene_index] == 0
                    @views z_score_per_environment_metacell_of_local_gene =
                        z_score_per_environment_metacell_per_local_gene[:, local_gene_index]
                    correlation_per_anchor = zero_cor_between_vector_and_matrix_columns(
                        z_score_per_environment_metacell_of_local_gene,
                        z_score_per_environment_metacell_per_anchor;
                        result = view(correlation_per_max_gene, 1:length(local_positions_of_anchors)),
                    )
                    @assert_vector(correlation_per_anchor, length(local_positions_of_anchors))
                    anchor_position = argmax(correlation_per_anchor)
                    correlation = correlation_per_anchor[anchor_position]
                    anchor_local_position = local_positions_of_anchors[anchor_position]
                    cluster_index = cluster_index_of_anchor_local_position[anchor_local_position]
                    if correlation >= min_orphan_correlation
                        cluster_index_per_local_gene[local_gene_index] = cluster_index
                        are_strong_UMIs_stale = true
                        if module_status_per_gene !== nothing
                            joined_gene_index = indices_of_local_genes[local_gene_index]
                            anchor_gene_index = indices_of_local_genes[anchor_local_position]
                            anchor_name = name_per_gene[anchor_gene_index]
                            module_status_per_gene[joined_gene_index] *= ",joined($(anchor_name))"
                        end
                    end
                end
            end

            if length(cluster_index_of_anchor_local_position) == 1
                break
            end

            if are_strong_UMIs_stale
                # Number the active clusters in the order of the anchors' dictionary, and give each local gene of an
                # active cluster that cluster's position.
                fill!(active_position_per_max_cluster, 0)
                n_active_clusters = 0
                for cluster_index in values(cluster_index_of_anchor_local_position)
                    n_active_clusters += 1
                    cluster_index_per_max_active_position[n_active_clusters] = cluster_index
                    active_position_per_max_cluster[cluster_index] = n_active_clusters
                end
                @views active_position_per_block_local_gene = active_position_per_local_gene[1:n_local_genes]
                fill!(active_position_per_block_local_gene, 0)
                for (local_gene_index, cluster_index) in enumerate(cluster_index_per_local_gene)
                    if cluster_index > 0
                        active_position_per_block_local_gene[local_gene_index] =
                            active_position_per_max_cluster[cluster_index]
                    end
                end
                fill_strongest_UMIs_per_strong_cell_per_active_cluster!(;
                    strongest_UMIs_per_strong_cell_per_active_cluster = view(
                        strongest_UMIs_per_strong_cell_per_max_cluster,
                        1:min_strong_cells,
                        1:n_active_clusters,
                    ),
                    UMIs_per_active_cluster = view(UMIs_per_max_cluster, 1:n_active_clusters),
                    active_position_per_local_gene = active_position_per_block_local_gene,
                    pool,
                    block_cell_indices,
                    batch_cell_position_per_cell,
                )

                # The strong UMIs of a cluster are those of its `min_strong_cells`-th strongest block cell, the
                # first (smallest) of its strongest UMIs.
                for active_position in 1:n_active_clusters
                    cluster_index = cluster_index_per_max_active_position[active_position]
                    strong_UMIs_per_max_cluster[cluster_index] =
                        strongest_UMIs_per_strong_cell_per_max_cluster[1, active_position]
                end
                are_strong_UMIs_stale = false
            end

            weakest_cluster_index = nothing
            weakest_cluster_strong_UMIs = nothing
            for cluster_index in values(cluster_index_of_anchor_local_position)
                cluster_strong_UMIs = strong_UMIs_per_max_cluster[cluster_index]
                if weakest_cluster_strong_UMIs === nothing || cluster_strong_UMIs < weakest_cluster_strong_UMIs
                    weakest_cluster_index = cluster_index
                    weakest_cluster_strong_UMIs = cluster_strong_UMIs
                end
            end

            @assert weakest_cluster_index !== nothing
            anchor_local_position = anchor_local_position_per_cluster[weakest_cluster_index]

            if weakest_cluster_strong_UMIs >= min_strong_UMIs
                break
            end

            is_in_weakest_cluster_per_local_gene = cluster_index_per_local_gene .== weakest_cluster_index
            if module_status_per_gene !== nothing
                module_status_per_gene[indices_of_local_genes[is_in_weakest_cluster_per_local_gene]] .*= ",weak_cluster"
            end
            cluster_index_per_local_gene[is_in_weakest_cluster_per_local_gene] .= 0
            anchor_local_position_per_cluster[weakest_cluster_index] = 0
            delete!(cluster_index_of_anchor_local_position, anchor_local_position)
        end
    end

    genes_indices_of_anchor_index = Dict{Int, Vector{Int}}()
    flame_timed("collect_gene_modules") do
        for (anchor_local_position, cluster_index) in cluster_index_of_anchor_local_position
            anchor_index = indices_of_local_genes[anchor_local_position]
            is_in_cluster_per_local_gene = cluster_index_per_local_gene .== cluster_index
            indices_of_cluster_genes = indices_of_local_genes[is_in_cluster_per_local_gene]
            genes_indices_of_anchor_index[anchor_index] = indices_of_cluster_genes
        end
    end

    return genes_indices_of_anchor_index
end

# Fill the `z_score_per_metacell_per_gene` with the z-score of the `log_fraction_per_metacell_per_gene` of each of the
# genes `gene_indices` over the metacells `metacell_indices`, using the sample standard deviation.
function fill_z_score_per_metacell_per_gene!(
    z_score_per_metacell_per_gene::AbstractMatrix{Float32},
    log_fraction_per_metacell_per_gene::AbstractMatrix{<:AbstractFloat},
    metacell_indices::AbstractVector{<:Integer},
    gene_indices::AbstractVector{<:Integer},
)::Nothing
    n_metacells = length(metacell_indices)
    @assert size(z_score_per_metacell_per_gene) == (n_metacells, length(gene_indices))
    for (gene_position, gene_index) in enumerate(gene_indices)
        sum_log_fractions = 0.0
        @checked_turbo for metacell_position in 1:n_metacells
            # `@turbo` would sign extend a narrow unsigned index.
            log_fraction = log_fraction_per_metacell_per_gene[Int(metacell_indices[metacell_position]), gene_index]
            z_score_per_metacell_per_gene[metacell_position, gene_position] = Float32(log_fraction)
            sum_log_fractions += Float64(log_fraction)
        end
        mean_log_fraction = sum_log_fractions / n_metacells

        sum_squared_deviations = 0.0
        @checked_turbo for metacell_position in 1:n_metacells
            deviation = Float64(z_score_per_metacell_per_gene[metacell_position, gene_position]) - mean_log_fraction
            sum_squared_deviations += deviation * deviation
        end
        std_log_fraction = sqrt(sum_squared_deviations / (n_metacells - 1))

        @checked_turbo for metacell_position in 1:n_metacells
            z_score_per_metacell_per_gene[metacell_position, gene_position] = Float32(
                (Float64(z_score_per_metacell_per_gene[metacell_position, gene_position]) - mean_log_fraction) /
                std_log_fraction,
            )
        end
    end

    return nothing
end

# The position in `column_indices` of the column of `value_per_row_per_column` at the smallest Euclidean distance from
# `value_per_row`. Ties go to the first position.
function closest_column_position(
    value_per_row::AbstractVector{<:AbstractFloat},
    value_per_row_per_column::AbstractMatrix{<:AbstractFloat},
    column_indices::AbstractVector{<:Integer},
)::Int
    closest_position = 0
    closest_squared_distance = Inf  # Only seeds the minimum (approved); the assert below checks a column was found.
    for (position, column_index) in enumerate(column_indices)
        squared_distance = 0.0
        @checked_turbo for row_index in eachindex(value_per_row)
            difference = Float64(value_per_row_per_column[row_index, column_index]) - Float64(value_per_row[row_index])
            squared_distance += difference * difference
        end
        if squared_distance < closest_squared_distance
            closest_position = position
            closest_squared_distance = squared_distance
        end
    end
    @assert closest_position > 0
    return closest_position
end

# Set `is_selected_per_gene` to the genes in the `is_in_column_per_gene` mask whose lateral flag is `is_lateral`. A
# sparse mask is read through its stored entries.
function fill_is_selected_per_gene!(
    is_selected_per_gene::AbstractVector{Bool},
    is_in_column_per_gene::Union{AbstractVector{Bool}, BitVector},
    is_lateral_per_gene::Union{AbstractVector{Bool}, BitVector};
    is_lateral::Bool,
)::Nothing
    if issparse(is_in_column_per_gene)
        fill!(is_selected_per_gene, false)
        for (gene_index, is_in_column) in
            zip(SparseArrays.nonzeroinds(is_in_column_per_gene), nonzeros(is_in_column_per_gene))
            is_selected_per_gene[gene_index] = is_in_column && is_lateral_per_gene[gene_index] == is_lateral
        end
    else
        is_selected_per_gene .= is_in_column_per_gene .& (is_lateral_per_gene .== is_lateral)
    end
    return nothing
end

# Fill the start of `metacell_index_per_max_position` with the indices of the metacells of
# `is_in_metacells_per_metacell`, in ascending order, and return a view of them. A sparse mask is read through its
# stored entries.
function fill_metacell_indices!(
    metacell_index_per_max_position::AbstractVector{<:Integer},
    is_in_metacells_per_metacell::Union{AbstractVector{Bool}, BitVector},
)::AbstractVector{<:Integer}
    n_metacells = 0
    if issparse(is_in_metacells_per_metacell)
        for (metacell_index, is_in_metacells) in
            zip(SparseArrays.nonzeroinds(is_in_metacells_per_metacell), nonzeros(is_in_metacells_per_metacell))
            if is_in_metacells
                n_metacells += 1
                metacell_index_per_max_position[n_metacells] = metacell_index
            end
        end
    else
        for (metacell_index, is_in_metacells) in enumerate(is_in_metacells_per_metacell)
            if is_in_metacells
                n_metacells += 1
                metacell_index_per_max_position[n_metacells] = metacell_index
            end
        end
    end
    return view(metacell_index_per_max_position, 1:n_metacells)
end

# Unselect each gene of `is_selected_per_gene` whose log fraction is the same in all the `metacell_indices`. Its
# z-scores over them would divide by a zero standard deviation, and a gene that doesn't vary there can't co-vary with
# the genes of a module.
function unselect_constant_genes!(
    is_selected_per_gene::AbstractVector{Bool},
    log_fraction_per_metacell_per_gene::AbstractMatrix{<:AbstractFloat},
    metacell_indices::AbstractVector{<:Integer},
)::Nothing
    @assert !isempty(metacell_indices)
    first_metacell_index = metacell_indices[1]
    for gene_index in eachindex(is_selected_per_gene)
        if is_selected_per_gene[gene_index]
            first_log_fraction = log_fraction_per_metacell_per_gene[first_metacell_index, gene_index]
            is_varying = false
            for metacell_index in metacell_indices
                if log_fraction_per_metacell_per_gene[metacell_index, gene_index] != first_log_fraction
                    is_varying = true
                    break
                end
            end
            is_selected_per_gene[gene_index] = is_varying
        end
    end
    return nothing
end

# Set each active cluster's column of `strongest_UMIs_per_strong_cell_per_active_cluster` to its largest sums of UMIs
# in one block cell, in ascending order. A local gene's active cluster is given by `active_position_per_local_gene`
# (zero for a local gene in no active cluster). Each block cell's entries of the local genes are read from the `pool`,
# at its `batch_cell_position_per_cell`. There must be at least as many block cells as strong cells, so a cluster's
# smallest strongest sum is its sum in its strong cell of that rank.
function fill_strongest_UMIs_per_strong_cell_per_active_cluster!(;
    strongest_UMIs_per_strong_cell_per_active_cluster::AbstractMatrix{UInt32},
    UMIs_per_active_cluster::AbstractVector{UInt32},
    active_position_per_local_gene::AbstractVector{<:Integer},
    pool::ColumnEntriesPool,
    block_cell_indices::AbstractVector{<:Integer},
    batch_cell_position_per_cell::AbstractVector{<:Integer},
)::Nothing
    n_strong_cells, n_active_clusters = size(strongest_UMIs_per_strong_cell_per_active_cluster)
    @assert length(UMIs_per_active_cluster) == n_active_clusters
    @assert length(block_cell_indices) >= n_strong_cells > 0
    fill!(strongest_UMIs_per_strong_cell_per_active_cluster, 0)
    @inbounds for cell_index in block_cell_indices
        batch_cell_position = batch_cell_position_per_cell[cell_index]
        first_entry = pool.first_entry_per_column_position[batch_cell_position]
        entries = first_entry:(first_entry + Int(pool.n_entries_per_column_position[batch_cell_position]) - 1)
        fill!(UMIs_per_active_cluster, 0)
        add_cell_UMIs_per_position!(
            UMIs_per_active_cluster,
            view(pool.row_position_per_entry, entries),
            view(pool.value_per_entry, entries),
            active_position_per_local_gene,
        )
        for active_position in 1:n_active_clusters
            cluster_UMIs = UMIs_per_active_cluster[active_position]
            if cluster_UMIs > strongest_UMIs_per_strong_cell_per_active_cluster[1, active_position]
                # Insert the cell's sum into the ascending strongest sums, dropping the smallest.
                strong_position = 1
                while strong_position < n_strong_cells &&
                      strongest_UMIs_per_strong_cell_per_active_cluster[strong_position + 1, active_position] <
                      cluster_UMIs
                    strongest_UMIs_per_strong_cell_per_active_cluster[strong_position, active_position] =
                        strongest_UMIs_per_strong_cell_per_active_cluster[strong_position + 1, active_position]
                    strong_position += 1
                end
                strongest_UMIs_per_strong_cell_per_active_cluster[strong_position, active_position] = cluster_UMIs
            end
        end
    end
    return nothing
end

end  # module
