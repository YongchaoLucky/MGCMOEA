function shapley_values = calculate_shapley_value(feasible_objs, alpha, beta, entropy_values)
    
    n = size(feasible_objs, 1); 
    shapley_values = zeros(1, size(feasible_objs, 2));
    v = compute_v(feasible_objs, entropy_values, alpha, beta);
    
    for i = 1:n
        S = feasible_objs(setdiff(1:n,i),:);    
        v_S = compute_v(S, entropy_values, alpha, beta);    
            
        shapley_values = shapley_values + v_S + v;
    end
    shapley_values = shapley_values/n;
    shapley_values =shapley_values/sum(shapley_values);
end