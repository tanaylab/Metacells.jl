import Metacells.AnalyzeGenes.rank_variables

# The rank of each variable by its definition: the minimal rank it has in any observation, then the mean of its scores
# in the observations where it has that rank (higher first).
function expected_rank_per_variable(score_per_variable_per_observation::AbstractMatrix)::Vector{Int}
    n_variables, n_observations = size(score_per_variable_per_observation)
    rank_per_variable_per_observation = Matrix{Int}(undef, n_variables, n_observations)
    for observation_index in 1:n_observations
        order = sortperm(score_per_variable_per_observation[:, observation_index]; rev = true)
        rank_per_variable_per_observation[order, observation_index] .= 1:n_variables
    end
    priority_per_variable = Tuple{Int, Float64}[]
    for variable_index in 1:n_variables
        min_rank = minimum(rank_per_variable_per_observation[variable_index, :])
        is_at_min_rank = rank_per_variable_per_observation[variable_index, :] .== min_rank
        scores = Float64.(score_per_variable_per_observation[variable_index, is_at_min_rank])
        push!(priority_per_variable, (min_rank, -sum(scores) / length(scores)))
    end
    rank_per_variable = Vector{Int}(undef, n_variables)
    rank_per_variable[sortperm(priority_per_variable)] .= 1:n_variables
    return rank_per_variable
end

nested_test("analyze_genes") do
    nested_test("compute_skeleton_report with a single skeleton") do
        # The only skeleton has no other skeleton to be assigned to, so it is counted for none.
        daf = MemoryDaf(; name = "skeleton_report!")
        add_axis!(daf, "gene", ["G1", "G2", "G3"])
        set_vector!(daf, "gene", "is_marker", [true, true, true])
        set_vector!(daf, "gene", "is_skeleton", [true, false, false])
        set_vector!(daf, "gene", "is_lateral", [false, false, true])
        set_matrix!(daf, "gene", "gene", "correlation_between_markers", Float32[1 0.5 0.4; 0.5 1 0.3; 0.4 0.3 1])
        add_axis!(daf, "base_block", ["B1"])
        set_matrix!(
            daf,
            "gene",
            "base_block",
            "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
            reshape(Float32[0.5, 0.6, 0.3], 3, 1),
        )
        base_daf = MemoryDaf(; name = "base!")
        add_axis!(base_daf, "gene", ["G1", "G2", "G3"])
        add_axis!(base_daf, "base_block", ["B1"])
        set_matrix!(
            base_daf,
            "gene",
            "base_block",
            "correlation_between_base_neighborhood_cells_and_punctuated_metacells",
            reshape(Float32[0.4, 0.4, 0.4], 3, 1),
        )
        data_frame = compute_skeleton_report(; daf, base_daf)
        @test data_frame[1, "gene"] == "G1"
        @test data_frame[1, "lat_#"] == 1
        @test data_frame[1, "pert_#"] == 1
        @test data_frame[1, "lat_imp_f"] == 0
        @test data_frame[1, "pert_imp_f"] == 1
        @test data_frame[1, "lat_deg_f"] == 1
        @test data_frame[1, "pert_deg_f"] == 0
        @test isapprox(data_frame[1, "lat_delta"], -0.1)
        @test isapprox(data_frame[1, "pert_delta"], 0.2)
    end

    nested_test("rank_variables") do
        rng = MersenneTwister(123)
        # Few distinct scores, so variables tie within observations and share minimal ranks.
        score_per_variable_per_observation = Float32.(rand(rng, 0:4, 30, 50))
        @test rank_variables(score_per_variable_per_observation) ==
              expected_rank_per_variable(score_per_variable_per_observation)
    end
end
