function [return_pop,selected_indices] = multi_criteria_game_model(pop,NP,VAR)
   
    decs = pop.decs;
    cons = pop.cons;
    objs = pop.objs;

    % 1. Calculate the total constraint violation value, 
    % and divide the solution set into feasible solution set and infeasible solution set.
    CV = sum(max(0,cons-VAR),2);
    feasible_idx = CV < 0;
    feasible_set = decs(feasible_idx,:);
    feasible_objs = objs(feasible_idx,:);

    if size(feasible_set,1) > NP
        % For individuals in the feasible solution set, 
        % the Silverman criterion is adopted to determine the bandwidth, 
        % and the local entropy values are calculated.
        bandwidth = (4/(3*size(feasible_set, 1)))^(1/5) * sum(std(feasible_set)); % Silverman's rule of thumb for bandwidth
        entropy_values = zeros(size(feasible_set, 1), 1);
        for i = 1:size(feasible_set, 1)
            p_xi = kde_density_estimation(feasible_set, feasible_set(i,:), bandwidth);
            entropy_values(i) = -log(p_xi + 1e-10);
        end

        % 3. Calculate the Shapley value
        alpha = sum(var(objs))./(sum(var(objs))+var(entropy_values));
        beta = var(entropy_values)./(sum(var(objs))+var(entropy_values));
        shapley_values = calculate_shapley_value(feasible_objs, alpha, beta, entropy_values);

        % 4. Normalized objective function values, entropy values, and Shapley values
        normalized_matrix = (feasible_objs - min(feasible_objs))./(max(feasible_objs) - min(feasible_objs));

        % 5. Calculate the information entropy Ej and entropy weight Wj of the indicators.
        weight_vector = calculate_entropy_and_weights(normalized_matrix);

        % 6. Construct the weighted decision matrix V
        weighted_matrix = normalized_matrix.*diag(weight_vector*shapley_values)';

        % 7. Select individuals using the TOPSIS method
        selected_indices = topsis_selection(weighted_matrix);
        selected_indices = selected_indices(1:NP);
    else
        % If the number of feasible solutions is insufficient, 
        % supplement them from the infeasible solution set in 
        % ascending order of constraint violation degree.
        [~, sorted_idx] = sort(CV);
        selected_indices = sorted_idx(1:NP);
    end

    Next = false(numel(pop),1);
    Next(selected_indices) = true;
    return_pop = pop(Next);
end





