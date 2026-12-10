# The compile cases which still compile, until the workload covers them; it shrinks to empty. A compile shows under the
# first case which needs it, so covering one may move a gap to a later case. The test fails if a case here stops
# compiling, so it must then be removed.
const KNOWN_COMPILE_GAPS = Set{String}([
    "absorb_cells!.files",
    "compute_blocks_modules!.files",
    "compute_cells_projection!.files",
    "compute_matrix_of_cells_dispersion_per_metacell_per_module!.files",
    "compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block!.files",
    "compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block!.packed",
    "compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block!.files",
    "compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_punctuated_metacells_per_gene_per_base_block!.files",
    "compute_matrix_of_correlation_between_markers_per_gene_per_gene!.files",
    "compute_matrix_of_correlation_between_neighborhood_cells_and_projected_metacells_per_gene_per_projected_block!.files",
    "compute_matrix_of_is_in_environment_per_metacell_per_block!.files",
    "compute_matrix_of_linear_fraction_per_gene_per_metacell!.files",
    "compute_matrix_of_log_linear_fraction_per_gene_per_block!.files",
    "compute_matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks!.files",
    "compute_matrix_of_UMIs_per_gene_per_block!.files",
    "compute_matrix_of_UMIs_per_gene_per_metacell!.files",
    "compute_metacells_blocks!.files",
    "compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!.files",
    "compute_vector_of_block_closest_by_pertinent_markers_per_cell!.files",
    "compute_vector_of_correlation_between_cells_and_punctuated_metacells_per_gene!.files",
    "compute_vector_of_correlation_between_cells_and_punctuated_metacells_per_gene!.packed",
    "compute_vector_of_is_correlated_with_skeleton_per_gene!.files",
    "compute_vector_of_is_skeleton_per_gene!.files",
    "compute_vector_of_marker_rank_per_gene!.files",
    "compute_vector_of_n_neighborhood_blocks_per_block!.files",
    "compute_vector_of_total_UMIs_per_block!.files",
    "compute_vector_of_total_UMIs_per_metacell!.files",
    "compute_vector_of_type_per_metacell_by_cells!.files",
    "compute_vector_of_type_per_metacell_by_cells!.packed",
    "sharpen_metacells!.files",
    "sharpen_round!.files",
    "sharpen_round!.packed",
])

nested_test("workloads") do
    nested_test("run_workload") do
        @test Metacells.Workloads.run_workload() === nothing
    end

    # Every case runs on a memory data set, and on each of its workload storages.
    nested_test("cases") do
        for compile_case in Metacells.Workloads.COMPILE_CASES
            for storage in ["memory"; compile_case.workload_storages]
                nested_test("$(compile_case.name).$(storage)") do
                    Metacells.Workloads.run_case(compile_case, storage)
                    @test true
                end
            end
        end
    end

    # Only the canary compiles in a fresh process, which loads the package as a user does (and the known gaps, until
    # the workload covers them).
    nested_test("compiles") do
        mktempdir() do directory
            trace = joinpath(directory, "trace.jl")
            julia = Base.julia_cmd().exec[1]
            package = dirname(@__DIR__)
            executor = joinpath(@__DIR__, "compile_executor.jl")
            # Debug logging compiles code (e.g. progress bars) a user's session doesn't, so it is off, as for a user.
            flags = `--project=$(package) --startup-file=no --threads=4 --trace-compile=$(trace)`
            output = read(addenv(`$(julia) $(flags) $(executor) $(trace)`, "JULIA_DEBUG" => ""), String)
            raised = Set{String}(split(line)[2] for line in split(output, "\n") if startswith(line, "RAISED "))
            new_gaps = sort!(collect(setdiff(raised, KNOWN_COMPILE_GAPS, ["canary"])))
            covered_gaps = sort!(collect(setdiff(KNOWN_COMPILE_GAPS, raised)))
            if !("canary" in raised) || !isempty(new_gaps)
                print(output)
            end
            @test "canary" in raised
            @test new_gaps == String[]
            @test covered_gaps == String[]
            return nothing
        end
    end
end
