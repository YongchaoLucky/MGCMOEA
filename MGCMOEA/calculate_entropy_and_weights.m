function  weight_vector = calculate_entropy_and_weights(matrix)
    n = size(matrix, 1);
    m = size(matrix, 2);
    
    entropy_vector = zeros(m, 1);
    for j = 1:m
        p_j = matrix(:,j) ./ sum(matrix(:,j));
        entropy_vector(j) = -sum(p_j .* log(p_j + eps)) / log(n + eps);
    end
    
    weight_vector = (1 - entropy_vector) / sum(1 - entropy_vector);
end