%% Macroeconometrics, Problem set 3. Matteo Almici, Juan Felipe Herrera, Dario Iori

clear all; clc; close all;

% Add path
P = genpath('C:\Users\juanf\OneDrive - Università Commerciale Luigi Bocconi\ESS\Classes\3rd semester\Macroeconometrics\Problem sets\PS3');addpath(P);
clear; 


%%%%%%%%%%%%%%
% Exercise 1 
%%%%%%%%%%%%%%

%% IRFS AND VARIANCE DECOMPOSITION POINT ESTIMATES

clear 
rng(2)
% Load data (only first sheet)
[data, ~, ~] = xlsread('data_ps3.xlsx', 1);

% Extract variables
logGDP = data(:, 1);
logPriceDeflator = data(:, 2);
FFR = data(:, 3);

% Combine variables into a matrix Y
Y = [logGDP, logPriceDeflator, FFR];


k = 1;          % Include constant term
nlags = 4;      % Number of lags
hor = 50;       % Horizon for impulse responses
K = 1000;       % size of ootstrap sample

% Estimate VAR model using varestimy
[redAR, sigma, sidui, R2, constant, Yhat, ex] = varestimy(nlags, Y, k);


% Retrieve coefficients for all lags
clear coeff
for r = 1:3
    temp = [];
for L = 1:nlags
    temp = [temp -squeeze(redAR(r,:,L+1))];
end
    coeff(r,:) = temp;
end
be = [constant(1:3) coeff];


% Cholesky decomposition of the reduced form variance covariance matrix
P = chol(sigma, 'lower');

% Build companion matrix to estimate impulse responses
[~, N] = size(Y);
AA = [];
for t = 2:nlags+1
    AA = [AA, squeeze(-redAR(:,:,t))];
end
if nlags > 1
    jota = [AA; [eye(N*(nlags-1)), zeros(N*(nlags-1), N)]];
else
    jota = AA;
end

% Compute impulse responses
IRF_point = zeros(N, N, hor);
for s = 1:hor
    IRF_j = jota^(s-1);
    IRF_point(:, :, s) = IRF_j(1:N, 1:N ,:) * P; %correct for contemporaneous effect
end

% Initialize the FEVD matrix for point estimates of the variance
% decomposition
FEVD_point = zeros(N, N, hor); 

% Compute the forecast error variance decomposition
for h = 1:hor
    for i = 1:N  % Response variable
        % Total forecast error variance for variable i at horizon h
        FEV_i = 0;
        for j = 1:N  % Sum over shocks
            FEV_i = FEV_i + sum(IRF_point(i, j, 1:h).^2);
        end
        for j = 1:N  % Shock
            % Contribution of shock j to variable i at horizon h
            FEV_i_j = sum(IRF_point(i, j, 1:h).^2);
            % FEVD is the contribution divided by total variance
            FEVD_point(i, j, h) = FEV_i_j / FEV_i;
        end
        % Validation: Check that contributions sum to 1
        if abs(sum(FEVD_point(i, :, h)) - 1) > 1e-10
            warning('FEVD contributions for variable %d at horizon %d do not sum to 1.', i, h);
        end
    end
end


%% BOOTSTRAP LOOP

% Initialize storage for bootstrapped IRFs
IRF_bootstrap = zeros(N, N, hor, K);  %4-d matrix to store bootstrap sample

FEVD_bootstrap = zeros(N, N, hor, K); %4-d matrix to store variance decompsition


% Bootstrap procedure
T = size(sidui, 1);
for k_boot = 1:K
    % Sample residuals with replacement using randi (notice we sample only
    % 200 residuals vectors given that we are estimating a VAR(4)
    indices = randi(T, T, 1);
    eps_tilde = sidui(indices, :); %build a new residual vector to generate Y_tilde

    % Generate bootstrap series
    Y_tilde = zeros(size(Y));
    Y_tilde(1:nlags, :) = Y(1:nlags, :); % Impose initial values

    for t = nlags + 1:size(Y, 1)
   
        regressors = [1];
    
    % Include lagged variables from lag 1 to nlags in the regressors
        for lag = 1:nlags

             regressors = [regressors Y_tilde(t - lag, :)];
             
        end
    % generate Y_tilede_t
    Y_tilde(t, :) = regressors * be.' + eps_tilde(t - nlags, :);
    end


    % Estimate VAR
    [redAR_boot, sigma_boot, ~, ~, ~, ~, ~] = varestimy(nlags, Y_tilde, k);

    % Cholesky decomposition
    P_boot = chol(sigma_boot, 'lower');

    % Build companion matrix for bootstrap sample
    AA_boot = [];

    for t_lag = 2:nlags+1
        AA_boot = [AA_boot, squeeze(-redAR_boot(:,:,t_lag))];
    end
    if nlags > 1
        jota_boot = [AA_boot; [eye(N*(nlags-1)), zeros(N*(nlags-1), N)]];
    else
        jota_boot = AA_boot;
    end

    % Compute impulse responses for bootstrap sample
    IRF_comp_boot = zeros(N, N, hor);

    for s = 1:hor
        IRF_j_boot = jota_boot^(s-1);
        IRF_comp_boot(:, :, s) = IRF_j_boot(1:N, 1:N ,:) * P_boot;
    end

    IRF_bootstrap(:, :, :, k_boot) = IRF_comp_boot;

     % Get the bootstrap IRFs for sample k
    IRF_boot = squeeze(IRF_bootstrap(:, :, :, k_boot));  % Dimensions: N x N x hor

    % Compute the forecast error variance decomposition for this bootstrap sample
    for h = 1:hor
        for i = 1:N  
           
            FEV_i = 0;
            for j = 1:N  
                FEV_i = FEV_i + sum(IRF_boot(i, j, 1:h).^2);
            end
            for j = 1:N 
                
                FEV_i_j = sum(IRF_boot(i, j, 1:h).^2);
               
                FEVD_bootstrap(i, j, h, k_boot) = FEV_i_j / FEV_i;
            end
        end
    end


end


%% COMPUTE CONFIDENCE BANDS
% Define variables and shocks for labeling
n_vars = 3;
variables = ["logGDP", "logPrice", "FFR"];           
shocks = ["logGDP shock", "logPrice shock", "Monetary shock"];         

% Compute the 95% confidence intervals from the bootstrap results
irf_5_perc = prctile(IRF_bootstrap, 2.5, 4);
irf_95_perc = prctile(IRF_bootstrap, 97.5, 4);


% Compute the 2.5th and 97.5th percentiles for the FEVDs
FEVD_lower = prctile(FEVD_bootstrap, 2.5, 4);  
FEVD_upper = prctile(FEVD_bootstrap, 97.5, 4); 


%% FIGURES
figure;
counter = 1;  

for i = 1:N
    for shock = 1:N
        
        subplot(N, N, counter);
        hold on;
        
        
        plot(0:hor - 1, squeeze(IRF_point(i, shock, :)), 'b', 'LineWidth', 1.5);
        
        
        plot(0:hor - 1, squeeze(irf_5_perc(i, shock, :)), 'r--', 'LineWidth', 1);
        plot(0:hor - 1, squeeze(irf_95_perc(i, shock, :)), 'r--', 'LineWidth', 1);
        
     
        title([shocks(shock) + " on " + variables(i)], 'Interpreter', 'none');
        xlabel('Time Horizon');
        ylabel('Response');
        
        
        grid on;
        if counter == 1
            legend('IRF', '95% conf. int.', 'Location', 'Best');
        end
        
        hold off;
        counter = counter + 1;  
    end
end


set(gcf, 'Position', [100, 100, 1200, 800]); 


variables = {'log(real GDP)', 'log(Price Deflator)', 'Federal Funds Rate'};
shocks = {'GDP Shock', 'Price Deflator Shock', 'Monetary Shock'};

figure;
for i = 1:N  
    for j = 1:N  
        subplot(N, N, (i-1)*N + j);
        hold on;
        
        plot(0:hor - 1, squeeze(FEVD_point(i, j, :)), 'k', 'LineWidth', 2);
        
        plot(0:hor - 1, squeeze(FEVD_lower(i, j, :)), 'r--', 'LineWidth', 1);
        plot(0:hor - 1, squeeze(FEVD_upper(i, j, :)), 'r--', 'LineWidth', 1);
        title(['FEVD of ', variables{i}, ' due to ', shocks{j}]);
        xlabel('Horizon');
        ylabel('Proportion of Variance');
        ylim([0, 1]);  
        grid on;
        if i == 1 && j == 1
            legend('Point Estimate', '95% Confidence Interval', 'Location', 'Best');
        end
        hold off;
    end
end
set(gcf, 'Position', [100, 100, 1200, 800]);  % Adjust figure size

% Define the horizons to display
selected_horizons = [1, 2, 3, 5, 9, 15, 50]; % Specific horizons (quarters) to display
num_horizons = numel(selected_horizons);

% Initialize cell array to hold table data in formatted strings
tableData = cell(2 * num_horizons + 1, N + 1); % +1 for headers, extra row for intervals

% Set up the headers
tableData{1, 1} = 'Horizon';
for i = 1:N
    tableData{1, i + 1} = variables{i};
end

% Fill in the data for each selected horizon
for h = 1:num_horizons
    horizon_idx = selected_horizons(h); % Get the index for this horizon
    tableData{2 * h, 1} = sprintf('%d', horizon_idx); % Set horizon

    for i = 1:N  % Loop over each variable
        % Contribution of the FFR shock (shock index 3) to variable i at horizon h
        point_est = FEVD_point(i, 3, horizon_idx) * 100; % Convert to percentage
        lower_bound = FEVD_lower(i, 3, horizon_idx) * 100;
        upper_bound = FEVD_upper(i, 3, horizon_idx) * 100;

        % Set the point estimate and interval in separate rows
        tableData{2 * h, i + 1} = sprintf('%.1f', point_est); % Point estimate
        tableData{2 * h + 1, i + 1} = sprintf('(%.1f, %.1f)', lower_bound, upper_bound); % Confidence interval
    end
end

% Create a figure for displaying the table
figure;
axis off; % Turn off the axis

% Plot the table as text within the figure
xPos = 0.1; % X position for the first column
yPos = 1;   % Start Y position for the table
rowHeight = 0.06; % Distance between rows

% Display headers
for col = 1:size(tableData, 2)
    text(xPos + (col-1) * 0.2, yPos, tableData{1, col}, 'FontWeight', 'bold', 'FontSize', 10, 'Interpreter', 'none');
end

% Display each row of data, alternating rows for estimates and intervals
for row = 2:size(tableData, 1)
    for col = 1:size(tableData, 2)
        % Set x and y position for each cell
        x = xPos + (col - 1) * 0.2;
        y = yPos - row * rowHeight;
        
        % Print the data
        if ~isempty(tableData{row, col})
            if mod(row, 2) == 0
                % Point estimates row (bold)
                text(x, y, tableData{row, col}, 'FontSize', 10, 'FontWeight', 'bold', 'Interpreter', 'none');
            else
                % Confidence intervals row (italic)
                text(x, y, tableData{row, col}, 'FontSize', 9, 'FontAngle', 'italic', 'Interpreter', 'none');
            end
        end
    end
end
% Create the title and modify its position
title_handle = title('FEVD (Monetary Policy Shock Contribution)', 'FontSize', 10);

% Get the current title position
currentTitlePosition = get(title_handle, 'Position');

% Adjust the title position by moving it up (increase the Y-coordinate)
newTitlePosition = currentTitlePosition + [0, 0.05, 0]; % Adjust 0.05 as needed to move up
set(title_handle, 'Position', newTitlePosition);

%% 
% Plot the variance decomposition
figure;
for i = 1:N
    % Extract variance decomposition for variable i
    data = squeeze(FEVD_point(i, :, :))'; % Dimensions: [horizon x shocks]
    % Create subplot for each variable
    subplot(N, 1, i);
    % Use the 'area' function and capture the handles
    h = area(1:hor, data, 'LineStyle', 'none');
    % Customize area colors (optional, otherwise MATLAB defaults are used)
    for j = 1:N
        h(j).FaceAlpha = 0.7; % Adjust transparency for better visualization
    end
    % Add titles, labels, and grid
    title(['Variance Decomposition of ', variables{i}]);
    xlabel('Horizon');
    ylabel('Variance Contribution');
    ylim([0 1]); % Ensure contributions sum to 1
    grid on;
    % Add legend for the first subplot only
    if i == 1
        legend(h, shocks, 'Location', 'southwest', 'Interpreter', 'latex');
    end
end
sgtitle('Variance Decomposition'); % Add a global title
set(gcf, 'Position', [100, 100, 1200, 800]);  % Adjust figure size
saveas(gcf,'FEVD_ex1.jpg');

%%%%%%%%%%%%%%
% Exercise 2
%%%%%%%%%%%%%%

%% PREPARING THE WORKSPACE
% Load data (only first sheet)
[data, ~, ~] = xlsread('data_ps3.xlsx', 2);

% Extract variables
logGDP = data(:, 1);
hours = data(:, 2);

% Taking logs
prod_hours_log = logGDP - log(hours);
hours_log = log(hours);
% first-differences
hours_fd = 100*diff(hours_log);
prod_hours_fd = diff(prod_hours_log);
gdp_fd = diff(logGDP);
% Set parameters
k = 1;          % Include constant term
nlags = 4;      % Number of lags
hor = 12;       % Horizon for impulse responses
K = 1000;       % Number of bootstrap replications
nvar = 2;
alpha = 0.05;
Y = [prod_hours_fd hours_fd];
% Estimate VAR model
[redAR, sigma, sidui, R2, constant, Yhat, ex] = varestimy(nlags, Y, k);

% Retrieve coefficients
% Retrieve coefficients for all lags
clear coeff
for r = 1:nvar
    temp = [];
for L = 1:nlags
    temp = [temp -squeeze(redAR(r,:,L+1))];
end
    coeff(r,:) = temp;
end
be = [constant(1:nvar) coeff];

%% Long run identification

C = eye(nvar);
        for t = 2:size(redAR, 3)
            C = C + squeeze(redAR(:, :, t));
        end
S=inv(C);
D1 = chol(S*sigma*S')';
G=C*D1;
%D1 is lower triangual therefore we are sure we have imposed the LR
%restriciton correctly
% Build companion matrix
[~, N] = size(Y);
AA = [];
for t = 2:nlags+1
    AA = [AA, squeeze(-redAR(:,:,t))];
end
if nlags > 1
    jota = [AA; [eye(N*(nlags-1)), zeros(N*(nlags-1), N)]];
else
    jota = AA;
end

% Compute impulse responses
IRF_point = zeros(N, N, hor);
for s = 1:hor
    IRF_j = jota^(s-1);
    IRF_point(:, :, s) = IRF_j(1:N, 1:N ,:) * G;
end



%% Cumulative bootstrap
% Initialize storage for bootstrapped IRFs
IRF_bootstrap = zeros(N, N, hor, K);

% Bootstrap procedure 
T = size(sidui, 1);
for k_boot = 1:K
    % Sample residuals with replacement
    indices = randi(T, T, 1);
    eps_tilde = sidui(indices, :); 

    % Generate bootstrap series
    Y_tilde = zeros(size(Y));
    Y_tilde(1:nlags, :) = Y(1:nlags, :); % Use actual initial values

    for t = nlags + 1:size(Y, 1)
    
        regressors = [1];

    % Include lagged variables from lag 1 to nlags
        for lag = 1:nlags

             regressors = [regressors Y_tilde(t - lag, :)];
             
        end
    
    Y_tilde(t, :) = regressors * be.' + eps_tilde(t - nlags, :);
    end

    %Estimate VAR on bootstrap sample
    [redAR_boot, sigma_boot, ~, ~, ~, ~, ~] = varestimy(nlags, Y_tilde, k);

    % Cholesky decomposition
    % P_boot = chol(sigma_boot, 'lower');
    C_boot = eye(nvar);
        for t = 2:size(redAR_boot, 3)
            C_boot = C_boot + squeeze(redAR_boot(:, :, t));
        end
    S_boot=inv(C_boot);
    D1_boot = chol(S_boot*sigma_boot*S_boot', "lower");
    G_boot=C_boot*D1_boot;
    
    % Build companion matrix for bootstrap sample
    AA_boot = [];

    for t_lag = 2:nlags+1
        AA_boot = [AA_boot, squeeze(-redAR_boot(:,:,t_lag))];
    end
    if nlags > 1
        jota_boot = [AA_boot; [eye(N*(nlags-1)), zeros(N*(nlags-1), N)]];
    else
        jota_boot = AA_boot;
    end
    % Compute impulse responses for bootstrap sample
    IRF_comp_boot = zeros(N, N, hor);

    for s = 1:hor
        IRF_j_boot = jota_boot^(s-1);
        IRF_comp_boot(:, :, s) = IRF_j_boot(1:N, 1:N ,:) * G_boot;
    end

    IRF_bootstrap(:, :, :, k_boot) = cumsum(IRF_comp_boot,3);

    
end

%% Plot
% Define variables and shocks for labeling
n_vars = 2;
variables = ["log_prod", "log_hours"];           % Variable names for responses
shocks = ["tech", "non-tech"];         % Shock types

% Compute the 95% confidence intervals from the bootstrap results
irf_5_perc = prctile(IRF_bootstrap, 2.5, 4);
irf_95_perc = prctile(IRF_bootstrap, 97.5, 4);

% Create figure for the IRFs
figure;
counter = 1;  % Counter for subplot positioning

for var = 1:n_vars
    for shock = 1:n_vars
        % Create subplot for each response-shock pair
        subplot(n_vars, n_vars, counter);
        hold on;
        
        % Plot the IRF point estimates
        plot(0:hor - 1, cumsum(squeeze(IRF_point(var, shock, :))), 'b', 'LineWidth', 1.5);
        
        % Plot the 95% confidence intervals
        plot(0:hor - 1, squeeze(irf_5_perc(var, shock, :)), 'r--', 'LineWidth', 1);
        plot(0:hor - 1, squeeze(irf_95_perc(var, shock, :)), 'r--', 'LineWidth', 1);
        
        % Title and labels
        title([shocks(shock) + " Shock, IRF for " + variables(var)], 'Interpreter', 'none');
        xlabel('Time Horizon');
        ylabel('Response');
        
        % Add grid and legend (suppress repeated legends in subplots)
        grid on;
        if counter == 1
            legend('IRF', '95% conf. int.', 'Location', 'Best');
        end        
        hold off;
        counter = counter + 1;  % Increment counter for next subplot
    end
end

% Adjust the figure layout for readability
set(gcf, 'Position', [100, 100, 1200, 800]);  % Resize figure window for better visibility


%% Lower and upper bands
% Compute the 95% confidence intervals from the bootstrap results
INF = prctile(IRF_bootstrap, 2.5, 4);
SUP = prctile(IRF_bootstrap, 97.5, 4);


%% REPLICATING GALI (1999) FIGURE 2
%**************************************************************************
% IMPULSE RESPONSE FUNCTIONS
%**************************************************************************
% plot Cumulative Impulse Response 


% plot prod response to supply shock
% Plot the IRF point estimates
figure;
subplot(3,2,1);
plot(cumsum(squeeze(IRF_point(1,1,:))),'-o', Color = "black");%ylim([0.4,1.1]);
hold on;
plot(squeeze(INF(1,1,:)),'-o', Color = "black");
hold on;
plot(squeeze(SUP(1,1,:)),'-o', Color = "black");
title('technology shock');
xlabel('productivity');
% plot prod response to nontechnology shock
subplot(3,2,2);
plot(cumsum(squeeze(IRF_point(1,2,:))),'-o', Color = "black");%ylim([-0.2,0.5]);
hold on;
plot(squeeze(INF(1,2,:)),'-o', Color = "black");
hold on;
plot(squeeze(SUP(1,2,:)),'-o', Color = "black");
title('Nontechnology shock');
xlabel('productivity');
% Computing gdp responses to shocks
IR_GDP1 = IRF_point(1,:,:) + IRF_point(2,:,:);
IRinf_GDP1 = INF(1,:,:) + INF(2,:,:);
IRsup_GDP1 = SUP(1,:,:) + SUP(2,:,:);
% plot output response to technology shock
subplot(3,2,3);
plot(cumsum(squeeze(IR_GDP1(1,1,:))),'-o', Color = "black");%ylim([-0.4,1.4]);
hold on;
plot(squeeze(IRinf_GDP1(1,1,:)),'-o', Color = "black");
hold on;
plot(squeeze(IRsup_GDP1(1,1,:)),'-o', Color = "black");
xlabel('GDP');
% plot output response to demand shock
subplot(3,2,4);
plot(cumsum(squeeze(IR_GDP1(1,2,:))),'-o', Color = "black");%ylim([0.6,1.8]);
hold on;
plot(squeeze(IRinf_GDP1(1,2,:)),'-o', Color = "black");
hold on;
plot(squeeze(IRsup_GDP1(1,2,:)),'-o', Color = "black");
xlabel('GDP');
subplot(3,2,5);
% plot hours response to technology shock
plot(cumsum(squeeze(IRF_point(2,1,:))),'-o', Color = "black");%ylim([-1,0.6]);
hold on;
plot(squeeze(INF(2,1,:)),'-o', Color = "black");
hold on;
plot(squeeze(SUP(2,1,:)),'-o', Color = "black");
xlabel('hours');
% plot hours response to nontechnology shock
subplot(3,2,6);
plot(cumsum(squeeze(IRF_point(2,2,:))),'-o', Color = "black");%ylim([0.4,1.8]);
hold on;
plot(squeeze(INF(2,2,:)),'-o', Color = "black");
hold on;
plot(squeeze(SUP(2,2,:)),'-o', Color = "black");
xlabel('hours');
saveas(gcf,'figure2.jpeg'); % save