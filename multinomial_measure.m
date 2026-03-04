% Multinomial measure
clear;
clc;

%% Deterministic
% Parameters
k = 10; % number of iterations
b = 3; % number of subintervals per split
m = [0.2, 0.3, 0.5]; % multipliers

% Initial interval and mass
intervals = [0, 1];
masses = 1;

% Cascade loop
for i = 1:k
    new_intervals = [];
    new_masses = [];
    
    for j = 1:size(intervals, 1)
        a = intervals(j,1);
        b_len = (intervals(j,2) - a) / b;
        mass = masses(j);

        % Subdivide interval into b parts and apply multipliers
        for beta = 0:b-1
            left = a + beta * b_len;
            right = left + b_len;
            new_intervals = [new_intervals; left, right];
            new_masses = [new_masses; mass * m(beta + 1)];
        end
    end

    intervals = new_intervals;
    masses = new_masses;
end

% Compute cdf \theta(t)
% Sort intervals by left edge to ensure correct step order
[~, idx] = sort(intervals(:,1));
intervals = intervals(idx,:);
masses = masses(idx);

%% Plot multifractal measure
x_vals = [];
y_vals = [];

for i = 1:size(intervals,1)
    a = intervals(i,1);
    b = intervals(i,2);
    h = masses(i);

    x_vals = [x_vals, a, b];
    y_vals = [y_vals, h, h];

    % Add vertical connector if not the last step
    if i < size(intervals,1)
        next_h = masses(i+1);
        x_vals = [x_vals, b, b];
        y_vals = [y_vals, h, next_h];
    end
end

figure;
plot(x_vals, y_vals, 'b');
title(['Multinomial Measure (deterministic) with b = ', num2str(b), ', k = ', num2str(k)]);
xlabel('x');
ylabel('Measure Density');
grid on;

%% Stochastic
clear;
clc;

% Parameters
k = 10; % number of iterations
b = 3; % number of subintervals per split
m_vals = [0.2, 0.3, 0.5]; % trinomial distribution for multipliers
p_vals = [0.4, 0.4, 0.2]; 

% Initial interval and mass
intervals = [0, 1];
masses = 1;

% Cascade loop
for i = 1:k
    new_intervals = [];
    new_masses = [];
    
    for j = 1:size(intervals, 1)
        a = intervals(j,1);
        b_len = (intervals(j,2) - a) / b;
        mass = masses(j);

        % Subdivide interval into b parts and apply multipliers
        for beta = 0:b-1
        left = a + beta * b_len;
        right = left + b_len;

        % Random multiplier from m_vals with probability p_vals
        chosen = randsample(m_vals, 1, true, p_vals);

        new_intervals = [new_intervals; left, right];
        new_masses = [new_masses; mass * chosen];
        end
    end

    intervals = new_intervals;
    masses = new_masses;
end

% Compute cdf \theta(t)
% Sort intervals by left edge to ensure correct step order
[~, idx] = sort(intervals(:,1));
intervals = intervals(idx,:);
masses = masses(idx);

%% Plot multifractal measure
x_vals = [];
y_vals = [];

for i = 1:size(intervals,1)
    a = intervals(i,1);
    b = intervals(i,2);
    h = masses(i);

    x_vals = [x_vals, a, b];
    y_vals = [y_vals, h, h];

    % Add vertical connector if not the last step
    if i < size(intervals,1)
        next_h = masses(i+1);
        x_vals = [x_vals, b, b];
        y_vals = [y_vals, h, next_h];
    end
end

figure;
plot(x_vals, y_vals, 'k');
title(['Multinomial Measure (stochastic) with b = 3 and k = ', num2str(k)]);
xlabel('x');
ylabel('Measure Density');
grid on;











