% Binomial Multifractal Model of Asset Returns (MMAR) with a binomial
% distribution for multipliers
clear;
clc;

% Parameters
T = 5000;
k = 10; % number of cascade levels
n = 2^k; % number of intervals
m0 = 0.6; % m_0
m1 = 1 - m0; % m_1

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

        if rand < 0.5
            left_mass = mass * m0;
            right_mass = mass * m1;
        else
            left_mass = mass * m1;
            right_mass = mass * m0;
        end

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
theta = theta / theta(end) * T;
edges = [edges; T];

% Simulate interpolation between Brownian motion and cdf multifractal
Z = randn(n,1); % standard normal increments
B = [0; cumsum(Z)] / sqrt(n); % scaled Brownian path on uniform time
X = interp1(linspace(0,T,n+1), B, theta, 'linear'); % B(\theta(t))

% Plot log prices
figure;
plot(edges, X, 'k');
xlabel('t'); ylabel('X(t)');
title('Binomial MMAR: X(t) = B(θ(t))');
grid on;

% Plot log returns
returns = diff(X);
t_mid = (edges(1:end-1) + edges(2:end)) / 2;  % plotting

figure;
plot(t_mid, returns, 'k');
xlabel('t');
ylabel('ΔX(t)');
title('Binomial MMAR: First Differences of X(t)');
grid on;

%% Partition function
% Parameters
q_vals = [0.5, 1, 2, 3, 5]; % moments
delta_t_vals = round(logspace(log10(2), log10(T/10), 100)); % Define different \Delta t's
delta_t_vals = unique(delta_t_vals);

log_dt = log(delta_t_vals(:));
zeta_estimates = zeros(size(q_vals));
colors = lines(length(q_vals));  % for plotting

figure; hold on;

% Compute partition function for each moment for each \Delta t
for q_idx = 1:length(q_vals) % for each moment
    q = q_vals(q_idx);
    S_q_vals = zeros(size(delta_t_vals));

    for k = 1:length(delta_t_vals) % for each \Delta t
        dt = delta_t_vals(k);
        indices = 1:dt:(length(X) - dt);
        increments = X(indices + dt) - X(indices);
        S_q_vals(k) = sum(abs(increments).^q);
    end

    % Log-log transform
    log_Sq = log(S_q_vals(:));

    % Linear fit to estimate zeta(q)
    X_design = [log_dt, ones(length(log_dt), 1)];
    beta = (X_design' * X_design) \ (X_design' * log_Sq);
    zeta_estimates(q_idx) = beta(1); %\hat{\tau}(q)

    % Vertical shift to start at zero
    log_Sq_shifted = log_Sq - log_Sq(1);

    % Plot partition functions
    plot(log_dt, log_Sq_shifted, '-', 'DisplayName', ['q = ', num2str(q)], ...
         'LineWidth', 1, 'Color', colors(q_idx,:));
end

xlabel('\Delta t');
ylabel('S_q(T,\Delta t)');
title('Binomial MMAR: Partition Functions for different q values');
legend('show');
grid on;

%% Plot of autocorrelation
maxLag = 500;
acf_sq = autocorr(returns.^2, 'NumLags', maxLag);
lags = 0:maxLag;

figure;
plot(lags, acf_sq, 'k');
xlabel('Lag');
ylabel('Autocorrelation');
title('Binomial MMAR: Autocorrelation of Squared Returns');
grid on;

N = length(returns);
conf = 1.96 / sqrt(N);

hold on;
yline(conf, '--', 'Color', [0.5 0.5 0.5]);
yline(-conf, '--', 'Color', [0.5 0.5 0.5]);
hold off;





