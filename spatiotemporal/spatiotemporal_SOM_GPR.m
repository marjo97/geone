%% ========================================================================
%  Spatiotemporal SOM + GPR Analysis on DEDT_Tot Data
%
%  Pipeline:
%   1. Load DEDT_Tot.mat and extract slices
%   2. For each slice:
%       - Clean data (remove NaNs / non-positive values)
%       - Log-transform Zn
%       - Interpolate to uniform grid
%       - (Optional) rotate/mirror grid for alignment
%       - Collect valid [X, Y, T, Zn] points
%   3. Normalize [X, Y, T] and prepare SOM input
%   4. Train SOM on [X, Y, T] (normalized)
%   5. Cluster SOM neurons with k-means
%   6. Project clusters back to data space & visualize
%   7. Detrend & fit global GPR on [X, Y, T]
%   8. Perform 10-fold cross-validation and compute metrics
%
%  REQUIREMENTS:
%   - File:         DEDT_Tot.mat   (containing a variable with 12x1 cell)
%   - Function:     Detrend.m      (user-defined)
%   - Toolboxes:    Deep Learning Toolbox (selforgmap, train)
%                   Statistics and Machine Learning Toolbox
%                   (kmeans, knnsearch, fitrgp, crossval, kfoldPredict, corr)
% ========================================================================

clear; close all; clc;

%% ========================================================================
%  1. Load data
% ========================================================================
fprintf('Loading data from DEDT_Tot.mat...\n');

temp = load('DEDT_Tot.mat');     % Load struct
DEDT_tot_struct = struct2cell(temp);

% Adapt this indexing if your variable name is different.
% Here we assume the second field is the 12x1 cell with {slice}(N x 3).
DEDT_tot_cell = DEDT_tot_struct{2};   % {12 x 1} cell

numSlices = length(DEDT_tot_cell);
gridSize  = 32;                     % Grid resolution for each slice

fprintf('Number of slices: %d\n', numSlices);

%% ========================================================================
%  2. Stack all slices: clean, grid, collect [X, Y, T, Zn]
% ========================================================================
X_all  = [];
Y_all  = [];
T_all  = [];
Zn_all = [];     % log-transformed values

for sliceIdx = 1:numSlices
    % --------------------------------------------------------------------
    % Extract raw data for this slice
    % DATA format: [X, Y, Zn]
    % --------------------------------------------------------------------
    data    = DEDT_tot_cell{sliceIdx}; % (N x 3)
    X_slice = data(:,1);
    Y_slice = data(:,2);
    Zn_slice = data(:,3);

    % --------------------------------------------------------------------
    % 2.1 Clean data: remove NaN and non-positive values
    % --------------------------------------------------------------------
    valid = ~isnan(Zn_slice) & (Zn_slice > 0);
    X_slice = X_slice(valid);
    Y_slice = Y_slice(valid);
    Zn_slice = Zn_slice(valid);

    % Log-transform AFTER cleaning
    Zn_slice = log(Zn_slice);

    fprintf('Slice %d/%d, Valid points: %d\n', ...
        sliceIdx, numSlices, length(Zn_slice));

    if isempty(Zn_slice)
        warning('Slice %d has no valid data. Skipping.', sliceIdx);
        continue;
    end

    % --------------------------------------------------------------------
    % 2.2 Interpolate onto a uniform grid
    % --------------------------------------------------------------------
    xGrid = linspace(min(X_slice), max(X_slice), gridSize);
    yGrid = linspace(min(Y_slice), max(Y_slice), gridSize);
    [X_grid, Y_grid] = meshgrid(xGrid, yGrid);

    % Interpolate using linear method
    Z_grid = griddata(X_slice, Y_slice, Zn_slice, X_grid, Y_grid, 'linear');

    % Mask of valid interpolated points
    mask = ~isnan(Z_grid);

    % --------------------------------------------------------------------
    % Optional: rotate/mirror (if needed to match orientation)
    % --------------------------------------------------------------------
    Z_grid = rot90(Z_grid, -1);
    Z_grid = fliplr(Z_grid);
    mask   = rot90(mask, -1);
    mask   = fliplr(mask);

    % --------------------------------------------------------------------
    % 2.3 Flatten and keep only valid grid points
    % --------------------------------------------------------------------
    X_flat  = X_grid(:);
    Y_flat  = Y_grid(:);
    Zn_flat = Z_grid(:);
    T_flat  = sliceIdx * ones(size(X_flat));  % Use slice index as time

    mask_flat = mask(:);

    % Keep only grid points where interpolation produced a value
    X_flat  = X_flat(mask_flat);
    Y_flat  = Y_flat(mask_flat);
    Zn_flat = Zn_flat(mask_flat);
    T_flat  = T_flat(mask_flat);

    % --------------------------------------------------------------------
    % Append to global arrays
    % --------------------------------------------------------------------
    X_all  = [X_all;  X_flat];
    Y_all  = [Y_all;  Y_flat];
    T_all  = [T_all;  T_flat];
    Zn_all = [Zn_all; Zn_flat];
end

fprintf('\nTOTAL spatiotemporal points: %d\n', numel(Zn_all));

%% ========================================================================
%  3. Normalize / standardize [X, Y, T]
% ========================================================================
X_mean = mean(X_all); X_std = std(X_all);
Y_mean = mean(Y_all); Y_std = std(Y_all);
T_mean = mean(T_all); T_std = std(T_all);

X_norm = (X_all - X_mean) / X_std;
Y_norm = (Y_all - Y_mean) / Y_std;
T_norm = (T_all - T_mean) / T_std;

fprintf('Input normalization ranges:\n');
fprintf('  X: [%.2f, %.2f]\n', min(X_norm), max(X_norm));
fprintf('  Y: [%.2f, %.2f]\n', min(Y_norm), max(Y_norm));
fprintf('  T: [%.2f, %.2f]\n', min(T_norm), max(T_norm));

%% ========================================================================
%  4. Prepare SOM input ([X, Y, T]) and train SOM
% ========================================================================
% SOM expects input as columns: (numFeatures x numSamples)
inputData_SOM = [X_norm, Y_norm, T_norm]';  

fprintf('SOM input data size: [%d features, %d samples]\n', size(inputData_SOM));

% Define SOM map size (2D grid)
mapSize = [32, 32];

% Fix random seed for reproducibility
rng(0);

% Create and train SOM
net = selforgmap(mapSize);

fprintf('Training SOM on normalized [X, Y, T]...\n');
net = train(net, inputData_SOM);

% SOM neuron weights in [X_norm, Y_norm, T_norm] space
neuronWeights_SOM = net.IW{1};   % (nNeurons x 3)
numNeurons_SOM    = prod(mapSize);

% For each data point, find nearest neuron (winner)
nearestNeurons_SOM = knnsearch(neuronWeights_SOM, inputData_SOM');

%% ========================================================================
%  5. SOM neuron activation counts (hit count matrix)
% ========================================================================
hitCountMatrix_SOM = zeros(mapSize);

for i = 1:numNeurons_SOM
    idxs = (nearestNeurons_SOM == i);
    [row, col] = ind2sub(mapSize, i);
    hitCountMatrix_SOM(row, col) = sum(idxs);
end

usedNeurons = sum(hitCountMatrix_SOM(:) > 0);

fprintf('\nFinished SOM training.\n');
fprintf('  Number of neurons: %d\n', numNeurons_SOM);
fprintf('  Hit count: min=%d, max=%d, mean=%.2f\n', ...
    min(hitCountMatrix_SOM(:)), ...
    max(hitCountMatrix_SOM(:)), ...
    mean(hitCountMatrix_SOM(:)));
fprintf('  Used neurons: %d (%.2f%%)\n', ...
    usedNeurons, 100 * usedNeurons / numNeurons_SOM);

%% ========================================================================
%  6. SOM heatmap of neuron activations
% ========================================================================
figure;
imagesc(hitCountMatrix_SOM);
title('Spatiotemporal SOM Neuron Activation Heatmap');
xlabel('Neuron X');
ylabel('Neuron Y');
colorbar;
colormap(parula);        % perceptual colormap
set(gca, 'YDir', 'normal', 'FontSize', 12);

%% ========================================================================
%  7. Cluster SOM neurons (k-means) and map clusters
% ========================================================================
numClusters = 6;   % adjust as desired

[idx_clusters, ~] = kmeans(neuronWeights_SOM, numClusters, 'Replicates', 5);

% Reshape neuron cluster IDs to mapSize for visualization
neuronClusterMap = reshape(idx_clusters, mapSize);

figure;
imagesc(neuronClusterMap);
title('SOM Neuron Clusters');
xlabel('Neuron X'); ylabel('Neuron Y');
colorbar;
colormap(lines(numClusters));
set(gca, 'YDir', 'normal', 'FontSize', 12);

% Assign cluster ID to each data point based on its winning neuron
data_clusterID = idx_clusters(nearestNeurons_SOM);

fprintf('\nCluster membership assigned for all data points.\n');

%% ========================================================================
%  8. Visualizations of clusters in different spaces
% ========================================================================

% 8.1 In physical (X, Y) space
figure;
scatter(X_all, Y_all, 20, data_clusterID, 'filled');
title('Data Points Colored by SOM Cluster (X,Y)');
xlabel('X'); ylabel('Y');
colormap(lines(numClusters));
colorbar;
axis equal tight;
set(gca, 'FontSize', 12);

% 8.2 In (T, Y) space
figure;
scatter(T_all, Y_all, 20, data_clusterID, 'filled');
title('SOM Cluster Membership in (T,Y) Space');
xlabel('T (Slice/Time)'); ylabel('Y');
colormap(lines(numClusters));
colorbar;
set(gca, 'FontSize', 12);

% 8.3 Cluster vs time
figure;
scatter(T_all, data_clusterID, 20, data_clusterID, 'filled');
title('Cluster Membership Across Time');
xlabel('T (Slice/Time)'); ylabel('Cluster ID');
colormap(lines(numClusters));
colorbar;
set(gca, 'FontSize', 12);

% 8.4 Mean Zn per neuron on SOM grid
meanZnPerNeuron = NaN(mapSize);
for i = 1:numNeurons_SOM
    idxs = find(nearestNeurons_SOM == i);
    [row, col] = ind2sub(mapSize, i);
    if ~isempty(idxs)
        meanZnPerNeuron(row, col) = mean(Zn_all(idxs));
    end
end

figure;
imagesc(meanZnPerNeuron);
title('Mean log(Zn) per SOM Neuron');
xlabel('Neuron X'); ylabel('Neuron Y');
colorbar;
colormap(parula);
set(gca, 'YDir', 'normal', 'FontSize', 12);

% 8.5 Data points in (X, T) space
figure;
scatter(X_all, T_all, 20, data_clusterID, 'filled');
title('SOM Cluster Membership in (X,T) Space');
xlabel('X'); ylabel('T (Slice/Time)');
colormap(lines(numClusters));
colorbar;
set(gca, 'FontSize', 12);

% 8.6 3D scatter in (X, Y, T)
figure;
scatter3(X_all, Y_all, T_all, 20, data_clusterID, 'filled');
title('SOM Cluster Membership in (X,Y,T) Space');
xlabel('X'); ylabel('Y'); zlabel('T');
colormap(lines(numClusters));
colorbar;
set(gca, 'FontSize', 12);

% 8.7 Summary of number of points per cluster
fprintf('\n--- Data Points per Cluster ---\n');
for c = 1:numClusters
    fprintf('Cluster %d: %d data points\n', c, sum(data_clusterID == c));
end
fprintf('Total data points: %d\n', length(data_clusterID));

%% ========================================================================
%  9. Global GPR on [X, Y, T] (log-space, detrended)
% ========================================================================
fprintf('\n==== FINAL GLOBAL SPATIOTEMPORAL GPR ====\n');

% Training set (global)
X_train_gpr = [X_all, Y_all, T_all];  % predictors
Y_train_gpr = Zn_all;                 % response (log-space Zn)

% Detrend in space (trend as function of X, Y only)
% Detrend must be a custom function: [Fluct, Res, LinTrend]
[Fluct_global, ~, LinTrend_global] = Detrend(X_all, Y_all, Zn_all, 1);

% Fit GPR on fluctuations with ARD squared-exponential kernel
fprintf('Training GPR (ARD Squared Exponential, hyperparameter optimization)...\n');
gprMdl_global = fitrgp( ...
    X_train_gpr, Fluct_global, ...
    'KernelFunction','ardsquaredexponential', ...
    'OptimizeHyperparameters','auto', ...
    'HyperparameterOptimizationOptions', ...
        struct('AcquisitionFunctionName','expected-improvement-plus'));

%% ========================================================================
%  10. Global GPR K-Fold Cross-Validation (10-fold)
% ========================================================================
fprintf('\nPerforming 10-Fold Cross-Validation for Global GPR...\n');

% Cross-validated model (same training data)
cvMdl = crossval(gprMdl_global, 'KFold', 10);

% Predictions on held-out folds (in fluctuation, log-space)
Zn_pred_cv_log_fluct = kfoldPredict(cvMdl);

% Reconstruct full prediction (add back linear trend)
LinTrendValues_all = [ones(size(X_train_gpr,1),1), X_train_gpr(:,1:2)] * LinTrend_global;
Zn_pred_cv_log_full = Zn_pred_cv_log_fluct + LinTrendValues_all;

% Convert back to original scale
Zn_pred_cv_exp   = exp(Zn_pred_cv_log_full);
Zn_true_original = exp(Y_train_gpr);

% Errors
ER_CV = Zn_pred_cv_exp - Zn_true_original;

% Metrics
RMSE = sqrt(mean(ER_CV.^2));
MAE  = mean(abs(ER_CV));
ME   = mean(ER_CV);
CCoe = corr(Zn_pred_cv_exp, Zn_true_original);

relative_errors = abs(ER_CV) ./ max(abs(Zn_true_original), eps);
E20 = sum(relative_errors <= 0.20) / numel(relative_errors) * 100;
E80 = sum(relative_errors <= 0.80) / numel(relative_errors) * 100;

disp('_____%%%%%%% GLOBAL GPR 10-Fold CV %%%%%%%_______');
disp(['RMSE: ' num2str(RMSE)]);
disp(['MAE: '  num2str(MAE)]);
disp(['ME: '   num2str(ME)]);
disp(['Correlation Coefficient: ' num2str(CCoe)]);
disp(['E20: ' num2str(E20) ' %']);
disp(['E80: ' num2str(E80) ' %']);
disp('_______________________________________________');

fprintf('\n==== DONE ====\n');