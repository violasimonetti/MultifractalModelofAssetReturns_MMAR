% Continuous Poisson Multifractal Measure (PMM)
clear;
clc;

% Parameters
T = 1; 
lambda = 1.09; % Base Poisson intensity
b = 2;
k = 12;
sigma2 = 0.1; % Variance of log-multiplier
var = sqrt(sigma2);
mu = -sigma2 / 2; % Mean to ensure E[M] = 1

% Initial interval and mass
int = [0 T];
mass = 1;

% Cascade loop
for i = 1:k
    n_int = [];
    n_mass = [];

    % Stage-specific intensity
    lambda_k = (b^i) * lambda;

    for j = 1:size(int,1)
        a = int(j,1); % Interval start
        e = int(j,2); % Interval end
        parent_len = e - a; % Parent interval length

        % Exponential inter-arrival times with stage-dependent lambda
        arrival_times = [];
        t = 0;

        while true % while sum of arrival times lower than length of parent interval

            delta = exprnd(1 / lambda_k); % Exponential arrival time
            t = t + delta;
            if t >= parent_len
                break;
            end

            arrival_times(end+1) = t;
        end

        % Construct breakpoints
        breakpoints = [a, a + arrival_times, e];
        num_sub = length(breakpoints) - 1;

        % Assign mass to each subinterval
        for s = 1:num_sub
            b1 = breakpoints(s);
            b2 = breakpoints(s+1);
            len = b2 - b1;

            % Lognormal multiplier
            Z = randn();
            logM = mu + var * Z;
            M = exp(logM);

            % Mass update (inherits from parent)
            new_mass = mass(j) * M * (len / parent_len);

            % Store new interval and mass
            n_int = [n_int; b1, b2];
            n_mass = [n_mass; new_mass];
        end
    end

    % Update for next stage
    int = n_int;
    mass = n_mass;
end


% Compute multifractal density \Omega(t)
omega = mass ./ (int(:,2) - int(:,1));
% save('omega_density.mat', 'omega'); % save for discrete version

%% Plot multifractal density \Omega
% Build step function for plotting
x = reshape([int(:,1) int(:,2)]', [], 1);
y = reshape([omega omega]', [], 1);

figure;
plot(x, y, 'k');
xlabel('Time');
ylabel('\Omega(t)');
title('Poisson Multifractal Density \Omega(t)');

%% Plot raw mass as step function
x = reshape([int(:,1) int(:,2)]', [], 1);
y = reshape([mass mass]', [], 1);

figure;
plot(x, y, 'k');
xlabel('Time');
ylabel('Mass');
title('Multifractal Measure: Mass per Interval');

%% Financial model
% Sort intervals to ensure proper ordering
[~, idx] = sort(int(:,1));
int = int(idx, :);
mass = mass(idx);

% Build a fine time grid
t_grid = linspace(0, T, 1000);
theta = zeros(size(t_grid));

% For each t, \theta(t) = sum of mass on completely on the left of t and
% partial mass of that interval that contains t:
% Total mass of intervals that are completely on the left of t
for i = 1:length(t_grid)
    t = t_grid(i);
    theta(i) = sum(mass(int(:,2) <= t));

    % Handle partially overlapping intervals
    idx_partial = find(int(:,1) <= t & int(:,2) > t);
    if ~isempty(idx_partial)
        j = idx_partial(1);
        len = int(j,2) - int(j,1);
        frac = (t - int(j,1)) / len;
        theta(i) = theta(i) + mass(j) * frac;
    end
end

% Brownian motion sampled at theta(t)
dtheta = diff(theta);                      
dB = sqrt(dtheta) .* randn(size(dtheta));
B_theta = [0, cumsum(dB)];

% Plot log prices
figure;
plot(t_grid, B_theta, 'k');
xlabel('Time t');
ylabel('X(t) = B(\theta(t))');
title('Continuous PMM: X(t) = B(θ(t))');
returns = diff(B_theta);

% Plot log returns
figure;
plot(t_grid(2:end), returns, 'k');
xlabel('Time t');
ylabel('X(t) - X(t-1)');
title('Continuous PMM: First Differences of X(t)');

%% Partition functions
% Reuse t_grid and B_theta from earlier simulation
X = B_theta;
t = t_grid;

% Parameters
q_vals = [0.5, 1, 2, 3, 5];  % moments
delta_t_vals = round(logspace(log10(2), log10(length(X)/10), 100)); % Define different \Delta t's
delta_t_vals = unique(delta_t_vals);

log_dt = log(delta_t_vals(:)); % Log-log scale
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

    % Vertical shift to align plots
    log_Sq_shifted = log_Sq - log_Sq(1);

    % Plot partition function
    plot(log_dt, log_Sq_shifted, '-', ...
         'DisplayName', ['q = ', num2str(q)], ...
         'LineWidth', 1.5, 'Color', colors(q_idx,:));
end

xlabel('log(\Delta t)');
ylabel('log S_q(\Delta t)');
title('Continuous PMM: Partition Functions for different q values');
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
title('Continuous PMM: Autocorrelation of Squared Returns');
grid on;

N = length(returns);
conf = 1.96 / sqrt(N);

hold on;
yline(conf, '--', 'Color', [0.5 0.5 0.5]);
yline(-conf, '--', 'Color', [0.5 0.5 0.5]);
hold off;




