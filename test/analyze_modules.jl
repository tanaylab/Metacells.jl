import Metacells.AnalyzeModules.compute_punctuated_distance_z_score_per_point!
import Metacells.AnalyzeModules.PunctuatedDistanceBuffers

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

nested_test("analyze_modules") do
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

        nested_test("two points") do
            value_per_dim_per_column = Float32[0 3; 0 4]
            z_score_per_point = Vector{Float32}(undef, 2)
            squared_distance_per_point = compute_punctuated_distance_z_score_per_point!(
                z_score_per_point,
                value_per_dim_per_column,
                1:2;
                buffers,
            )
            @test z_score_per_point == [0, 0]
            @test squared_distance_per_point == [6.25, 6.25]
        end

        nested_test("three points") do
            # Each point's two other points are at the same distance from their own center.
            value_per_dim_per_column = Float32[0 3 7; 0 4 1]
            z_score_per_point = Vector{Float32}(undef, 3)
            compute_punctuated_distance_z_score_per_point!(z_score_per_point, value_per_dim_per_column, 1:3; buffers)
            @test z_score_per_point == [0, 0, 0]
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
end
