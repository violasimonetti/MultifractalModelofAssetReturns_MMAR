% Binomial Multifractal Model of Asset Returns (MMAR) with lognormal multipliers
clear;
clc;

% Parameters
k = 10;
n = 2^k;
H = 0.5; % coarse Holder exponent (H = 0.5 standard Brownian motion)
T = 6000;
br = 2; % branching factor

% Parameters for log normal distribution
lambda = 1.11; % must be > 1
sigma2 = 0.32;
sigma = sqrt(sigma2);

% Initial interval and mass
intervals = [0, T];
masses = 1;

% Cascade loop
for i = 1:k
    new_intervals = [];
    new_masses = [];

    for j = 1:size(intervals,1)
        a = intervals(j,1);
        b = intervals(j,2);
        mid = (a + b)/2;
        mass = masses(j);
        
        % Draw log-normal multipliers independently
        Z0 = normrnd(lambda, sigma);
        Z1 = normrnd(lambda, sigma);
        m0 = br^(-Z0);
        m1 = br^(-Z1);

        % Normalize so m0 + m1 = 1 (conserve mass)
        total = m0 + m1;
        m0 = m0 / total;
        m1 = m1 / total;

        left_mass = mass * m0;
        right_mass = mass * m1;

        new_intervals = [new_intervals; a, mid; mid, b];
        new_masses = [new_masses; left_mass; right_mass];
    end

    intervals = new_intervals;
    masses = new_masses;
end

%% Financial model
% Compute CDF \theta(t)
[~, idx] = sort(intervals(:,1));
intervals = intervals(idx,:);
masses = masses(idx);

edges = intervals(:,1);
theta = [0; cumsum(masses)];

% Normalize
theta = theta / theta(end)*T;
edges = [edges; T];

% Simulate fractional Brownian motion
% Time grid
t_grid = linspace(0, T, n+1)';
dt = 1 / n;

% Covariance matrix for B_H
cov_matrix = zeros(n+1);
for i = 1:n+1
    for j = 1:n+1
        cov_matrix(i,j) = 0.5 * (abs(t_grid(i))^(2*H) + abs(t_grid(j))^(2*H) - abs(t_grid(i)-t_grid(j))^(2*H));
    end
end

% Simulate one path via Cholesky decomposition
L = chol(cov_matrix + 1e-10 * eye(n+1), 'lower');  % small jitter for stability
Z = randn(n+1, 1);
B_H = L * Z;
B_H = B_H - mean(B_H);
B_H = B_H / std(B_H); 

% Simulate interpolation of fractional brownian motion with cdf
% multifractal
X = interp1(t_grid, B_H, theta, 'linear');

% Plot log returns
figure;
plot(edges, X, 'k');
title('Binomial MMAR (log-normal multipliers): X(t) = B(θ(t))');
xlabel('t'); ylabel('X(t)');
grid on;

% Plot returns
returns = diff(X);
t_mid = (edges(1:end-1) + edges(2:end)) / 2;

figure;
plot(t_mid, returns, 'k');
xlabel('t'); ylabel('ΔX(t)');
title('Binomial MMAR (log-normal multipliers): First Differences of X(t)');
grid on;

%% Plot of autocorrelation
maxLag = 500;
acf_sq = autocorr(returns.^2, 'NumLags', maxLag);
lags = 0:maxLag;

figure;
plot(lags, acf_sq, 'k');
xlabel('Lag');
ylabel('Autocorrelation');
title('Binomial MMAR (log-normal multipliers): Autocorrelation of Squared Returns');
grid on;

N = length(returns);
conf = 1.96 / sqrt(N);

hold on;
yline(conf, '--', 'Color', [0.5 0.5 0.5]);
yline(-conf, '--', 'Color', [0.5 0.5 0.5]);
hold off;















