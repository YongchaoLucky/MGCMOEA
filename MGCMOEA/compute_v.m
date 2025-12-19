function v = compute_v(S, entropy_values, alpha, beta)
    obj_sum = sum(S);
    entropy_sum = sum(entropy_values); 

    v = alpha * obj_sum + beta * entropy_sum;
end
