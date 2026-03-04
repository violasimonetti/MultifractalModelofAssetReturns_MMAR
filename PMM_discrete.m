% Discretized version of the Poisson multifractal model (PMM)
clear;
clc;

% Parameters
c = 3;
bar_k = 7;
T_star = c^bar_k;
N = T_star;

lambda = 1.09;
b = 2;

% Trinomial distribution for M
M_vals = [0.65, 1.0, 2.6];
M_probs = [0.5, 0.39, 0.11];

% Precompute gamma_k values for unit time steps
gamma = zeros(1, bar_k);
for k = 1:bar_k
    gamma(k) = 1 - exp(-lambda * b^(k-1) * 1 / T_star);
end

% Omega density for high frequency components
load('omega_density.mat', 'omega');
omega_prob = omega / sum(omega); % normalize to probability

% Initialize arrays
M = zeros(bar_k, N); % multipliers
Omega = zeros(1, N); % high frequency component
mu = zeros(1, N); % mass

% Initialization at time t = 1 (interval [0,1])
for i = 1:bar_k
    M(i,1) = randsample(M_vals, 1, true, M_probs);
end
Omega(1) = randsample(omega, 1, true, omega_prob);
mu(1) = c^(-bar_k) * prod(M(:,1)) * Omega(1);

% Intervals [1,2],...,[T*-1,T*]
for t = 2:N

    % Sample kappa_t (inverse cdf method - draw from uniform density)
    u = rand(); % from uniform
    prod_term = 1; % initialize p_k
    selected = false; % flag

    for k = 1:bar_k
        p_k = gamma(k) * prod_term;
        if u < p_k
            kappa = k;
            selected = true;
            break;
        end
        prod_term = prod_term * (1 - gamma(k)); % update p_k
    end
    
    % If a kappa not selected set it equal to bar_k+1 (only high frequency
    % component changes)
    if ~selected 
        kappa = bar_k + 1;
    end

    % Update multipliers
    for i = 1:bar_k
        if i < kappa
            M(i, t) = M(i, t-1);  % Unchanged
        else
            M(i, t) = randsample(M_vals, 1, true, M_probs);  % Resample
        end
    end

    % Sample new Omega_t
    Omega(t) = randsample(omega, 1, true, omega_prob);

    % Compute multifractal mass on interval [t-1, t]
    mu(t) = c^(-bar_k) * prod(M(:, t)) * Omega(t);
end

%% Plot multifractal measure
time_grid = 1:N;
figure;
plot(time_grid, mu, 'k');
xlim([time_grid(1), time_grid(end)]);
xlabel('Time t');
ylabel('\mu[t-1, t]');
title('Discretized Poisson Multifractal Measure');
grid on;

%% Financial model
% Define \theta(t) from \mu(t)
T = 1;
theta = cumsum(mu);
theta = theta / theta(end) * T;  % Normalize so \theta(T*) = T

% Simulate interpolation between Brownian and cdf of multifractal
dtheta = diff(theta);
dB = sqrt(dtheta) .* randn(size(dtheta));
X = [0, cumsum(dB)];

% Plot log prices
t_grid = linspace(0, T, length(X));
figure;
plot(t_grid, X, 'k');
xlabel('Time t');
ylabel('X(t) = B(\theta(t))');
title('Discrete PMM: X(t) = B(\theta^*(t))');
grid on;

% Plot log returns
returns = diff(X);
t_mid = (t_grid(1:end-1) + t_grid(2:end)) / 2;

figure;
plot(t_mid, returns, 'k');
xlabel('Time t');
ylabel('\Delta X(t)');
title('Discrete PMM: First Differences of X(t)');
grid on;

%% Plot of autocorrelation
maxLag = 500;
acf_sq = autocorr(returns.^2, 'NumLags', maxLag);
lags = 0:maxLag;

figure;
plot(lags, acf_sq, 'k');
xlabel('Lag');
ylabel('Autocorrelation');
title('Discrete PMM: Autocorrelation of Squared Returns');
grid on;

N = length(returns);
conf = 1.96 / sqrt(N);

hold on;
yline(conf, '--', 'Color', [0.5 0.5 0.5]);
yline(-conf, '--', 'Color', [0.5 0.5 0.5]);
hold off;

















