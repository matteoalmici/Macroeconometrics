%% Macroeconometrics, Problem set 3. Matteo Almici, Juan Felipe Herrera, Dario Iori

clear all; clc; close all;

% Add path
P = genpath('C:\Users\juanf\OneDrive - Università Commerciale Luigi Bocconi\ESS\Classes\3rd semester\Macroeconometrics\Problem sets\PS4');addpath(P);
clear; 


%%%%%%%%%%%%%%%%%%
% Exercise 4 and 5
%%%%%%%%%%%%%%%%%%

n = 2;           % Number of variables
k = 1;           % Include constant term
nlags = 2;       % Number of lags
hor = 20;        % Horizon for impulse responses
S =  1000;       % Monte Carlo sample size
T = 250;         % Series length
nlags_diff_1 = 1; %lags for 5.2
nlags_diff_2 = 4; %lags for 5.3

%% THEORETICAL IRFS

% Define the A1 and A2 matrices
A1 = [0, 0; 0.5, 7/12];
A2 = [0.4, 0.5; 0, 0];

% Construct the 3D matrix redAR_theor
redAR_t = zeros(n, n, nlags+1); % Initialize a 3D matrix of zeros
redAR_t(:, :, 1) = eye(n);      % Store the identity matrix in the first slice
redAR_t(:, :, 2) = -A1;         % Store -A1 in the second slice
redAR_t(:, :, 3) = -A2;         % Store -A2 in the third slice

% Build companion matrix to estimate impulse responses
AA = [];
for t = 2:nlags+1
    AA = [AA, squeeze(-redAR_t(:,:,t))];
end
jota = [AA; [eye(n*(nlags-1)), zeros(n*(nlags-1), n)]];

% Compute theoretical impulse responses
IRF_point = zeros(n, n, hor);
for h = 1:hor
    IRF_j = jota^(h-1);
    IRF_point(:, :, h) = IRF_j(1:n, 1:n); 
end

% Plot the theoretical impulse responses

% Set up the figure
figure;
titles = ["Response of y_1 to \epsilon_1", "Response of y_ to \epsilon_2", ...
          "Response of y_2 to \epsilon_1", "Response of y_2 to \epsilon_2"];
for i = 1:n  % Loop over variables
    for j = 1:n  % Loop over shocks
        subplot(n, n, (i-1)*n + j); % Create a subplot for each response-shock pair
        plot(0:hor-1, squeeze(IRF_point(i, j, :)), 'LineWidth', 1.5); % Extract the specific IRF
        title(titles((i-1)*n + j)); % Add a title
        xlabel('Horizon');
        ylabel('Response');
        grid on;
    end
end
set(gcf, 'Position', [100, 100, 1200, 800]);  % Adjust figure size
saveas(gcf,'Ex4.jpg');
%% Monte Carlo Simulations and VAR in levels estimation

IRF_MC = zeros(n, n, hor, S);  % initialize irfs matrix
rng(453756);       %set a seed for replicability
for s = 1:S

    % Initialize y_sim
y_sim_lev = zeros(n, T); % y_sim is n x T

epsilon = randn(n, T); % Generate n x T matrix of standard normal errors

% Set initial values
y_sim_lev(:, 1) = epsilon(:, 1); % Initial value at time t = 1
y_sim_lev(:, 2) = A1 * y_sim_lev(:, 1) + epsilon(:, 2); % Initial value at time t = 2

% Generate data recursively
for t = 3:T
    y_sim_lev(:, t) = A1 * y_sim_lev(:, t-1) + A2 * y_sim_lev(:, t-2) + epsilon(:, t);
end

y_sim_lev = y_sim_lev'; %transpose for correct visualization

    % Estimate VAR 
    [redAR_mc, ~, ~, ~, ~, ~, ~] = varestimy(nlags, y_sim_lev, k);

    % Build companion matrix for the estimated VAR
    AA_MC = [];
    for t_lag = 2:nlags+1
        AA_MC = [AA_MC, squeeze(-redAR_mc(:,:,t_lag))];
    end
    jota_mc = [AA_MC; [eye(n*(nlags-1)), zeros(n*(nlags-1), n)]];

    % Compute impulse responses for the estimated VAR
    IRF_comp_mc = zeros(n, n, hor);
    for h = 1:hor
        IRF_j_mc = jota_mc^(h-1);
        IRF_comp_mc(:, :, h) = IRF_j_mc(1:n, 1:n);
    end

    % Store the impulse responses
    IRF_MC(:, :, :, s) = IRF_comp_mc;
end

% Step 1: Compute the mean IRF
IRF_mean = mean(IRF_MC, 4);  % Dimensions: n x n x hor

% Step 2: Compute the 2.5th and 97.5th percentiles (95% confidence intervals)
IRF_lower = zeros(n, n, hor);
IRF_upper = zeros(n, n, hor);

for i = 1:n  % Loop over variables (responses)
    for j = 1:n  % Loop over shocks
        % Extract the IRFs for variable i in response to shock j across simulations
        IRFs_ij = squeeze(IRF_MC(i, j, :, :));  % Dimensions: hor x S

        % Compute the 2.5th and 97.5th percentiles for each horizon
        IRF_lower(i, j, :) = prctile(IRFs_ij', 2.5);   % Dimensions: 1 x hor
        IRF_upper(i, j, :) = prctile(IRFs_ij', 97.5);  % Dimensions: 1 x hor
    end
end

% Step 3: Plot the mean IRF with 95% confidence intervals as dashed lines
figure;
for i = 1:n
    for j = 1:n
        subplot(n, n, (i-1)*n + j);
        h = 0:hor-1;  % Horizon vector

        % Extract the mean IRF and confidence intervals
        mean_IRF = squeeze(IRF_mean(i, j, :));  % Dimensions: hor x 1
        lower_CI = squeeze(IRF_lower(i, j, :));
        upper_CI = squeeze(IRF_upper(i, j, :));

        % Plot the mean IRF
        plot(h, mean_IRF, 'b', 'LineWidth', 1.5);
        hold on;

        % Plot the confidence intervals as dashed lines
        plot(h, lower_CI, '--r', 'LineWidth', 1);
        plot(h, upper_CI, '--r', 'LineWidth', 1);

        % Optional: Plot the theoretical IRF (if available)
        % theoretical_IRF = squeeze(IRF_point(i, j, :));
        % plot(h, theoretical_IRF, 'k--', 'LineWidth', 1.5);

        % Add labels, title, and legend
        title(['Response of y_', num2str(i), ' to \epsilon_', num2str(j)]);
        xlabel('Horizon');
        ylabel('Response');
        grid on;
        legend('Mean IRF', '95% CI ', 'Location', 'Best');
        hold off;
    end
end
set(gcf, 'Position', [100, 100, 1200, 800]);  % Adjust figure size
saveas(gcf,'Ex5_a.jpg');

%% Monte Carlo Simulations and VAR in first differences estimation (VAR(1))

IRF_MC_diff = zeros(n, n, hor, S);  % Initialize IRFs matrix for differences
rng(453756);       %set a seed for replicability
for s = 1:S

    % Initialize y_sim
    y_sim_dif = zeros(n, T); % y_sim is n x T

    epsilon = randn(n, T); % Generate n x T matrix of standard normal errors

    % Set initial values
    y_sim_dif(:, 1) = epsilon(:, 1); % Initial value at time t = 1
    y_sim_dif(:, 2) = A1 * y_sim_dif(:, 1) + epsilon(:, 2); % Initial value at time t = 2

    % Generate data recursively
    for t = 3:T
        y_sim_dif(:, t) = A1 * y_sim_dif(:, t-1) + A2 * y_sim_dif(:, t-2) + epsilon(:, t);
    end

    y_sim_dif = y_sim_dif'; % Transpose for correct visualization

    % Compute first differences
    dy_sim = diff(y_sim_dif); % (T-1) x n

    % Estimate VAR on first differences
    [redAR_mc_diff, ~, ~, ~, ~, ~, ~] = varestimy(nlags_diff_1, dy_sim, k);

    % Build companion matrix for the estimated VAR in differences
    AA_MC_diff = [];
    for t_lag = 2:nlags_diff_1+1
        AA_MC_diff = [AA_MC_diff, squeeze(-redAR_mc_diff(:,:,t_lag))];
    end
    jota_mc_diff = [AA_MC_diff; [eye(n*(nlags_diff_1-1)), zeros(n*(nlags_diff_1-1), n)]];

    % Compute impulse responses for the differenced VAR
    IRF_comp_mc_diff = zeros(n, n, hor);
    for h = 1:hor
        IRF_j_mc_diff = jota_mc_diff^(h-1);
        IRF_comp_mc_diff(:, :, h) = IRF_j_mc_diff(1:n, 1:n);
    end

    % Accumulate the impulse responses to get the responses for levels
    IRF_comp_mc_levels = cumsum(IRF_comp_mc_diff, 3);

    % Store the accumulated impulse responses
    IRF_MC_diff(:, :, :, s) = IRF_comp_mc_levels;

end

% Step 1: Compute the mean IRF
IRF_mean_diff = mean(IRF_MC_diff, 4);  % Dimensions: n x n x hor

% Step 2: Compute the 5th and 95th percentiles (90% confidence intervals)
IRF_lower_diff = zeros(n, n, hor);
IRF_upper_diff = zeros(n, n, hor);

for i = 1:n  % Loop over variables (responses)
    for j = 1:n  % Loop over shocks
        % Extract the IRFs for variable i in response to shock j across simulations
        IRFs_ij_diff = squeeze(IRF_MC_diff(i, j, :, :));  % Dimensions: hor x S

        % Compute the 5th and 95th percentiles for each horizon
        IRF_lower_diff(i, j, :) = prctile(IRFs_ij_diff', 5);   % Dimensions: 1 x hor
        IRF_upper_diff(i, j, :) = prctile(IRFs_ij_diff', 95);  % Dimensions: 1 x hor
    end
end

% Step 3: Plot the mean IRF with 90% confidence intervals as dashed lines
figure;
for i = 1:n
    for j = 1:n
        subplot(n, n, (i-1)*n + j);
        h = 0:hor-1;  % Horizon vector

        % Extract the mean IRF and confidence intervals
        mean_IRF_diff = squeeze(IRF_mean_diff(i, j, :));  % Dimensions: hor x 1
        lower_CI_diff = squeeze(IRF_lower_diff(i, j, :));
        upper_CI_diff = squeeze(IRF_upper_diff(i, j, :));

        % Plot the mean IRF
        plot(h, mean_IRF_diff, 'b', 'LineWidth', 1.5);
        hold on;

        % Plot the confidence intervals as dashed lines
        plot(h, lower_CI_diff, '--r', 'LineWidth', 1);
        plot(h, upper_CI_diff, '--r', 'LineWidth', 1);

        % Optional: Plot the theoretical IRF (if available)
        % theoretical_IRF = squeeze(IRF_point(i, j, :));
        % plot(h, theoretical_IRF, 'k--', 'LineWidth', 1.5);

        % Add labels, title, and legend
        title(['Response of y_', num2str(i), ' to \epsilon_', num2str(j)]);
        xlabel('Horizon');
        ylabel('Response');
        grid on;
        legend('Mean IRF', '90% CI', 'Location', 'Best');
        hold off;
    end
end
set(gcf, 'Position', [100, 100, 1200, 800]);  % Adjust figure size
saveas(gcf,'Ex5_b.jpg');
%% Monte Carlo Simulations and VAR in first differences estimation (VAR(4))

IRF_MC_diff = zeros(n, n, hor, S);  % Initialize IRFs matrix for differences
rng(453756);       %set a seed for replicability
for s = 1:S

    % Initialize y_sim
    y_sim_dif_4 = zeros(n, T); % y_sim is n x T

    epsilon = randn(n, T); % Generate n x T matrix of standard normal errors

    % Set initial values
    y_sim_dif_4(:, 1) = epsilon(:, 1); % Initial value at time t = 1
    y_sim_dif_4(:, 2) = A1 * y_sim_dif_4(:, 1) + epsilon(:, 2); % Initial value at time t = 2

    % Generate data recursively
    for t = 3:T
        y_sim_dif_4(:, t) = A1 * y_sim_dif_4(:, t-1) + A2 * y_sim_dif_4(:, t-2) + epsilon(:, t);
    end

    y_sim_dif_4 = y_sim_dif_4'; % Transpose for correct visualization

    % Compute first differences
    dy_sim = diff(y_sim_dif_4); % (T-1) x n

    % Estimate VAR on first differences
    [redAR_mc_diff, ~, ~, ~, ~, ~, ~] = varestimy(nlags_diff_2, dy_sim, k);

    % Build companion matrix for the estimated VAR in differences
    AA_MC_diff = [];
    for t_lag = 2:nlags_diff_2+1
        AA_MC_diff = [AA_MC_diff, squeeze(-redAR_mc_diff(:,:,t_lag))];
    end
    jota_mc_diff = [AA_MC_diff; [eye(n*(nlags_diff_2-1)), zeros(n*(nlags_diff_2-1), n)]];

    % Compute impulse responses for the differenced VAR
    IRF_comp_mc_diff = zeros(n, n, hor);
    for h = 1:hor
        IRF_j_mc_diff = jota_mc_diff^(h-1);
        IRF_comp_mc_diff(:, :, h) = IRF_j_mc_diff(1:n, 1:n);
    end

    % Accumulate the impulse responses to get the responses for levels
    IRF_comp_mc_levels = cumsum(IRF_comp_mc_diff, 3);

    % Store the accumulated impulse responses
    IRF_MC_diff(:, :, :, s) = IRF_comp_mc_levels;

end

% Step 1: Compute the mean IRF
IRF_mean_diff = mean(IRF_MC_diff, 4);  % Dimensions: n x n x hor

% Step 2: Compute the 5th and 95th percentiles (90% confidence intervals)
IRF_lower_diff = zeros(n, n, hor);
IRF_upper_diff = zeros(n, n, hor);

for i = 1:n  % Loop over variables (responses)
    for j = 1:n  % Loop over shocks
        % Extract the IRFs for variable i in response to shock j across simulations
        IRFs_ij_diff = squeeze(IRF_MC_diff(i, j, :, :));  % Dimensions: hor x S

        % Compute the 5th and 95th percentiles for each horizon
        IRF_lower_diff(i, j, :) = prctile(IRFs_ij_diff', 5);   % Dimensions: 1 x hor
        IRF_upper_diff(i, j, :) = prctile(IRFs_ij_diff', 95);  % Dimensions: 1 x hor
    end
end

% Step 3: Plot the mean IRF with 90% confidence intervals as dashed lines
figure;
for i = 1:n
    for j = 1:n
        subplot(n, n, (i-1)*n + j);
        h = 0:hor-1;  % Horizon vector

        % Extract the mean IRF and confidence intervals
        mean_IRF_diff = squeeze(IRF_mean_diff(i, j, :));  % Dimensions: hor x 1
        lower_CI_diff = squeeze(IRF_lower_diff(i, j, :));
        upper_CI_diff = squeeze(IRF_upper_diff(i, j, :));

        % Plot the mean IRF
        plot(h, mean_IRF_diff, 'b', 'LineWidth', 1.5);
        hold on;

        % Plot the confidence intervals as dashed lines
        plot(h, lower_CI_diff, '--r', 'LineWidth', 1);
        plot(h, upper_CI_diff, '--r', 'LineWidth', 1);

        % Optional: Plot the theoretical IRF (if available)
        % theoretical_IRF = squeeze(IRF_point(i, j, :));
        % plot(h, theoretical_IRF, 'k--', 'LineWidth', 1.5);

        % Add labels, title, and legend
        title(['Response of y_', num2str(i), ' to \epsilon_', num2str(j)]);
        xlabel('Horizon');
        ylabel('Response');
        grid on;
        legend('Mean IRF', '90% CI', 'Location', 'Best');
        hold off;
    end
end
set(gcf, 'Position', [100, 100, 1200, 800]);  % Adjust figure size
saveas(gcf,'Ex5_c.jpg');
%% Monte Carlo Simulations and Johansen Procedure
% Initialize storage for IRFs
IRF_MC_JOHANSEN = zeros(n, n, hor, S);
rng(453756);       %set a seed for replicability
for s = 1:S
    % Simulate data
    y_sim_J = zeros(n, T);
    epsilon = randn(n, T);

    % Initial values
    y_sim_J(:, 1) = epsilon(:, 1);
    y_sim_J(:, 2) = A1 * y_sim_J(:, 1) + epsilon(:, 2);

    % Generate data recursively
    for t = 3:T
        y_sim_J(:, t) = A1 * y_sim_J(:, t - 1) + A2 * y_sim_J(:, t - 2) + epsilon(:, t);
    end

    y_sim_J = y_sim_J'; % Transpose to T x n

    % Compute first differences
    dy_sim = diff(y_sim_J); % (T-1) x n

    % Define VAR order
    p = nlags;

    % Create lagged differences
    dy_lags = lagmatrix(dy_sim, 1:(p - 1)); % (T-1) x n*(p-1)

    % Remove initial rows with NaNs
    valid_idx = p:(size(dy_sim, 1));

    % First regression: Delta y_t on lagged Delta y_t
    Y_u = dy_sim(valid_idx, :);
    X_u = dy_lags(valid_idx, :);
    X_u = [X_u, ones(length(valid_idx), 1)]; % Add intercept
    beta_u = X_u \ Y_u;
    resid_u = Y_u - X_u * beta_u; % Residuals u_t

    % Second regression: y_{t-1} on lagged Delta y_t
    Y_v = y_sim_J(valid_idx, :); % y_{t-1}
    X_v = dy_lags(valid_idx, :); % Same lagged differences without intercept
    X_v = [X_v, ones(length(valid_idx), 1)]; % Add intercept
    beta_v = X_v \ Y_v;
    resid_v = Y_v - X_v * beta_v; % Residuals v_t

    % Compute canonical covariance matrices
    T_eff = length(valid_idx);
    Sigma_UU = (resid_u' * resid_u) / T_eff;
    Sigma_VV = (resid_v' * resid_v) / T_eff;
    Sigma_UV = (resid_u' * resid_v) / T_eff;
    Sigma_VU = Sigma_UV';

    % Compute matrix for eigenvalue problem
    [eigvecs, eigvals_matrix] = eig(inv(Sigma_VV) * Sigma_VU * inv(Sigma_UU) * Sigma_UV);
    eigvals = diag(eigvals_matrix);

    % Sort eigenvalues and eigenvectors
    [~, idx] = sort(eigvals, 'descend');
    eigvecs = eigvecs(:, idx);
    eigvals = eigvals(idx);

    % Normalize eigenvectors as suggested by Johansen
    A_normalized = zeros(size(eigvecs));
    for i = 1:size(eigvecs, 2)
        a_i = eigvecs(:, i);
        norm_factor = sqrt(a_i' * Sigma_VV * a_i);
        A_normalized(:, i) = a_i / norm_factor;
    end

    A_hat = A_normalized(:, 1); % n x 1 vector

    % Compute xi_0_hat and B_hat
    xi_0_hat = Sigma_UV * A_hat * A_hat';
    B_hat = -Sigma_UV * A_hat;

    % Extract coefficients from first regression (beta_u)
    big_pi_1 = beta_u(1:end-1, :); % Exclude intercept
 
    % Extract coefficients from second regression (beta_v)
    big_xi_1 = beta_v(1:end-1, :); % Exclude intercept

    xi_1_hat = big_pi_1 - xi_0_hat * big_xi_1; %compute xi_1 hat
    
    % Long-run matrix Pi_hat
    Phi_hat = B_hat * A_hat';

% Construct the 3D matrix redAR_theor
redAR_j = zeros(n, n, nlags+1); % Initialize a 3D matrix of zeros
redAR_j(:, :, 1) = eye(n);      % Store the identity matrix in the first slice
redAR_j(:, :, 2) = - eye(n)- xi_1_hat - xi_0_hat;         % Store y_t-1 VAR in levels coefficients in the second slice
redAR_j(:, :, 3) = xi_1_hat;         % Store y_t-2 VAR in levels coefficients in the third slice
   
    % Build the companion matrix
    AA = [];
    for t_lag = 2:nlags + 1
        AA = [AA, squeeze(-redAR_j(:, :, t_lag))];
    end
    jota_j = [AA; [eye(n * (p - 1)), zeros(n * (p - 1), n)]];

    % Compute impulse responses
    IRF_comp_mc = zeros(n, n, hor);
    for h = 1:hor
        IRF_j_mc = jota_j^(h - 1);
        IRF_comp_mc(:, :, h) = IRF_j_mc(1:n, 1:n);
    end

    % Store the impulse responses
    IRF_MC_JOHANSEN(:, :, :, s) = IRF_comp_mc;
end

% After simulations, compute mean and confidence intervals
IRF_mean_JOHANSEN = mean(IRF_MC_JOHANSEN, 4);
IRF_lower_JOHANSEN = prctile(IRF_MC_JOHANSEN, 2.5, 4);
IRF_upper_JOHANSEN = prctile(IRF_MC_JOHANSEN, 97.5, 4);

% Step 3: Plot the mean IRF with 90% confidence intervals as dashed lines
figure;
for i = 1:n
    for j = 1:n
        subplot(n, n, (i - 1)*n + j);
        h = 0:hor - 1;  % Horizon vector

        % Extract the mean IRF and confidence intervals
        mean_IRF_JOHANSEN = squeeze(IRF_mean_JOHANSEN(j, i, :));
        lower_CI_JOHANSEN = squeeze(IRF_lower_JOHANSEN(j, i, :));
        upper_CI_JOHANSEN = squeeze(IRF_upper_JOHANSEN(j, i, :));

        % Plot the mean IRF
        plot(h, mean_IRF_JOHANSEN, 'b', 'LineWidth', 1.5);
        hold on;

        % Plot the confidence intervals as dashed lines
        plot(h, lower_CI_JOHANSEN, '--r', 'LineWidth', 1);
        plot(h, upper_CI_JOHANSEN, '--r', 'LineWidth', 1);

        % Optional: Plot the theoretical IRF (if available)
        % theoretical_IRF = squeeze(IRF_point(i, j, :));
        % plot(h, theoretical_IRF, 'k--', 'LineWidth', 1.5);

        % Add labels, title, and legend
        title(['Response of y_', num2str(i), ' to \epsilon_', num2str(j)]);
        xlabel('Horizon');
        ylabel('Response');
        grid on;
        legend('Mean IRF', '90% CI', 'Location', 'Best');
        hold off;
    end
end
set(gcf, 'Position', [100, 100, 1200, 800]);  % Adjust figure size
saveas(gcf,'Ex5_d.jpg');