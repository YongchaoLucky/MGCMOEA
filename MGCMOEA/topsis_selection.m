function indices = topsis_selection(weighted_matrix)
    V_plus = min(weighted_matrix); % 正理想解
    V_minus = max(weighted_matrix); % 负理想解
    
    d_plus = sqrt(sum((weighted_matrix - V_plus).^2, 2));
    d_minus = sqrt(sum((weighted_matrix - V_minus).^2, 2));
    
    C = d_minus ./ (d_plus + d_minus);
    [~, indices] = sort(C, 'descend');

end