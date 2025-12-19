function density = kde_density_estimation(data, xi, bandwidth)

    n = size(data, 1); 
    D = size(data, 2); 
    sum_exp = 0;
    if n == 1
        k = 1;
    else
        k = min(round(n/2),20);
    end
    idx = randperm(n,k);
    for j = idx
        sum_exp = sum_exp + exp(-norm(data(j,:) - xi)^2 / (2*bandwidth^2));
    end
    density = sum_exp / (n * bandwidth^D);
end