clear;
clc;

% Parameters
d = 0.75; % fractional differencing parameter
beta = 0.7; % AR(1) parameter
w = 0.1;
nu = 7;
K = 1000; % truncation lag
T = 6000; % number of final returns you want
B = 1000;

% Preallocate arrays
epsilon = zeros(T + B, 1);
h = zeros(T + B, 1);
r = zeros(T + B, 1);
lambda = zeros(K, 1);
delta = zeros(K, 1);

% Compute delta_k recursively
for k = 2:K
    if k == 2
        delta(k) = (k - 1 - d) / k;
    else
        delta(k) = delta(k - 1) * (k - 1 - d) / k;
    end
end

% Compute lambda_k recursively
for k = 2:K
    if k == 2
        lambda(k - 1) = delta(k);  % lambda_1 = delta_2
    else
        lambda(k - 1) = beta * lambda(k - 2) + delta(k);
    end
end

% Simulate FIGARCH(1,d,0)
for t = (K + 1):(T + B)
    h_sum = 0;
    for k = 2:K
        h_sum = h_sum + (beta * lambda(k - 1) + delta(k)) * epsilon(t - k)^2;
    end
    h(t) = w / (1 - beta) + (d - beta) * epsilon(t - 1)^2 + h_sum;

    % Avoid negative or zero variance
    h(t) = max(h(t), 1e-8);

    % Simulate return
    z = randn;
    epsilon(t) = z * sqrt(h(t));
    r(t) = epsilon(t);
end

% Discard burn-in period
r = r(B + 1:end);
h = h(B + 1:end);


























