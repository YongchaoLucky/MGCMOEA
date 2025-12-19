
function  [N_1,N_2]=Dynamic_game_allocation_mechanism(Problem,P1,P2,VAR)

    CV_1 = sum(max(0,P1.cons-VAR),2); 
    CV_2 = sum(max(0,P2.cons-VAR),2); 

    feasible_set = P1.decs;
    bandwidth = (4/(3*size(feasible_set, 1)))^(1/5) * sum(std(feasible_set)); % Silverman's rule of thumb for bandwidth
    entropy_values = zeros(size(feasible_set, 1), 1);
    for i = 1:size(feasible_set, 1)
        p_xi = kde_density_estimation(feasible_set, feasible_set(i,:), bandwidth);
        entropy_values(i) = -log(p_xi + 1e-10);
    end
    H_1 = abs(entropy_values); 
    
    feasible_set = P2.decs;
    bandwidth = (4/(3*size(feasible_set, 1)))^(1/5) * sum(std(feasible_set)); % Silverman's rule of thumb for bandwidth
    entropy_values = zeros(size(feasible_set, 1), 1);
    for i = 1:size(feasible_set, 1)
        p_xi = kde_density_estimation(feasible_set, feasible_set(i,:), bandwidth);
        entropy_values(i) = -log(p_xi + 1e-10);
    end
    H_2 = abs(entropy_values); 

    F_1 = P1.objs; 
    F_2 = P2.objs; 
    

    V_1 = sum(CV_1);
    V_2 = sum(CV_2);
    tilde_V_1 = V_1 / (V_1 + V_2 + 1e-10);
    tilde_V_2 = V_2 / (V_1 + V_2 + 1e-10);
    

    H_1_sum = sum(H_1);
    H_2_sum = sum(H_2);
    tilde_H_1 = H_1_sum / (H_1_sum + H_2_sum);
    tilde_H_2 = H_2_sum / (H_1_sum + H_2_sum);

    F_star = min([F_1; F_2]); 
    D_1 = calculateHausdorffDistance(F_1, F_star);
    D_2 = calculateHausdorffDistance(F_2, F_star);
    tilde_D_1 = D_1 / (D_1 + D_2);
    tilde_D_2 = D_2 / (D_1 + D_2);

    U_1 = tilde_H_1 * (1 - tilde_D_1) * (1 - tilde_V_1);
    U_2 = tilde_H_2 * (1 - tilde_D_2) * (1 - tilde_V_2);

    alpha = Problem.FE / Problem.maxFE;
    
    N_1 = max(1,min(2*Problem.N,max(1,round(2*Problem.N * (U_1^alpha) / (U_1^alpha + U_2^alpha)))));
    N_2 = max(1,2*Problem.N-N_1);

end


function D = calculateHausdorffDistance(F, F_star)
    dist_matrix_1 = pdist2(F, F_star);
    d1 = min(dist_matrix_1, [], 2);
    dist_matrix_2 = pdist2(F_star, F);
    d2 = min(dist_matrix_2, [], 2);
    D = max(max(d1), max(d2));
end