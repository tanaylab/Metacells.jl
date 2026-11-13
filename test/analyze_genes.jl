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
    nested_test("rank_variables") do
        rng = MersenneTwister(123)
        # Few distinct scores, so variables tie within observations and share minimal ranks.
        score_per_variable_per_observation = Float32.(rand(rng, 0:4, 30, 50))
        @test rank_variables(score_per_variable_per_observation) ==
              expected_rank_per_variable(score_per_variable_per_observation)
    end
end
