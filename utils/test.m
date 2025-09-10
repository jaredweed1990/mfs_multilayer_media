function w = test(N)
    theta = pi * (0:N-1)' / (N-1);
    w = zeros(N,1);
    w(1) = 1 / (N-1);
    w(N) = w(1);
    for k = 2:N-1
        w(k) = 2 / (N-1) * (1 - cos(theta(k)));
    end
    w = w / sum(w);  % normalize
end