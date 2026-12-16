% homework
close all
clearvars
clc
%% 
basePath = fullfile('data', 'A2MB');

subjectDirs = dir(fullfile(basePath, 'A2MB*'));
subjectDirs = subjectDirs([subjectDirs.isdir]);  

numSubj = numel(subjectDirs);

% Preallocate
results = cell(numSubj, 1);
temporary_data = struct('WMprinc', cell(numSubj,1), ...
                        'CSFprinc', cell(numSubj,1), ...
                        'Motion_regressors', cell(numSubj,1), ...
                        'tac_filtered', cell(numSubj,1));

L_wm = zeros(numSubj,1);
L_CSF = zeros(numSubj,1);

%% First loop: elaboration for each subject

for i = 1:numSubj
    subjectName = subjectDirs(i).name;
    %
    subjectPath = fullfile(basePath, subjectName);

    fprintf('Elaboration on subject %s (%d di %d)...\n', subjectName, i, numSubj);
    
    try
        
        load(fullfile(subjectPath, 'atlas_sampled_timeseries.mat'));
        load(fullfile(subjectPath, 'estimated_motion.mat'));
    catch
        warning('Error while loading subject %s', subjectName);
        continue;
    end

    % POINT 1: Non cortical/subcortical ROI exclusion
  
    excluded_labels = [38, 39, 71, 72, 73, 49, 50];
    roi_labels = [malfROI.label];
    
    included_idx = ~ismember(roi_labels, excluded_labels);

    % Extract time series
    tac_full = [malfROI.tac];  % 225 x (nROI)
    tac_full = reshape(tac_full, 225, []);
    tac = tac_full(:, included_idx);
    
    % POINT 2: High pass filter
    TR = 2.6; % TR standard
    cutoff = 1/128;
    [b, a] = butter(2, cutoff/(1/(2*TR)), 'high');
    tac_filtered = filtfilt(b, a, tac);

    % POINT 3: Components to keep

    % WM
    if explained_variance_WM(1) > 50
        L_wm(i) = 1;
    else
        numPC_WM = find(explained_variance_WM >= 50, 1);
        wm_PC = WMprinc(:, 1:numPC_WM);
        L_wm(i) = numPC_WM;
    end

    % CSF
    if explained_variance_CSF(1) > 70
        L_CSF(i) = 1;
    else
        numPC_CSF = find(explained_variance_CSF >= 70, 1);
        csf_PC = CSFprinc(:, 1:numPC_CSF);
        L_CSF(i) = numPC_CSF;
    end
    
    % Save necessary data for the second loop
    temporary_data(i).WMprinc = WMprinc;
    temporary_data(i).CSFprinc = CSFprinc;
    temporary_data(i).Motion_regressors = Motion_regressors;
    temporary_data(i).tac_filtered = tac_filtered;
end

disp("Vector with WM principal components for each subject ")
disp(L_wm')

disp("Vector with CSF principal components for each subject ")
disp(L_CSF')

%% Mean components calculation
meanPC_wm = round(mean(L_wm));
meanPC_CSF = round(mean(L_CSF));

disp(["Mean number of WM principal components -->" ,  meanPC_wm])
disp(["Mean number of CSF principal components -->", meanPC_CSF])

%% Second loop: regression and data cleaning

for i = 1:numSubj
   
    WMprinc = temporary_data(i).WMprinc;
    CSFprinc = temporary_data(i).CSFprinc;
    Motion_regressors = temporary_data(i).Motion_regressors;
    tac_filtered = temporary_data(i).tac_filtered;
    
    wm_PC = WMprinc(:, 1:meanPC_wm);
    csf_PC = CSFprinc(:, 1: meanPC_CSF);

    % first order derivate of motion parameter
    dmotion = [zeros(1,6); diff(Motion_regressors)];
    
    % Regressor matrix
    X = [Motion_regressors, dmotion, wm_PC, csf_PC];
    X = zscore(X);

    % Regression for each ROI
    Y = tac_filtered;
    beta = (X' * X) \ X' * Y;
    Y_clean = Y - X * beta;

    results{i} = Y_clean;
end

%% POINT 4: FINAL MATRIX

processed_fMRI = NaN(225, 99, numSubj);

firstPath = fullfile(basePath, subjectDirs(1).name, 'atlas_sampled_timeseries.mat');
data = load(firstPath, 'malfROI');
roi_labels = [data.malfROI.label];

for i = 1:numSubj
    fprintf('Processing subject %d: %s\n', i, subjectDirs(i).name);
    processed_fMRI(:, included_idx, i) = results{i};
end

%% POINT 5: FC matrices

FC_Pearson = cell(numSubj, 1);
pval_Pearson = cell(numSubj, 1);
FC_Partial = cell(numSubj, 1);
pval_Partial = cell(numSubj, 1); 

ROI_valid= sum(included_idx);

for i = 1:numSubj
    fprintf('Correlation for subject %d...\n', i);

    data = processed_fMRI(:, :, i); 

    data_valid = data(:, included_idx); 

    % Pearson correlation
    [FC_p,  pval_p] = corr(data_valid);
    % Z Fisher transformation
    FC_z = atanh(FC_p);

    % Partial correlation
    [FC_pa, pval_pa] = partialcorr(data_valid);
    % Z Fisher transformation
    FC_z_pa = atanh(FC_pa);

    FC_Pearson{i} = FC_p;
    pval_Pearson{i} = pval_p;
    FC_Partial{i} = FC_pa;
    pval_Partial{i} = pval_pa;

    FCz_Pearson{i} = FC_z;
    FCz_pa_Pearson{i} = FC_z_pa; 


end

%
% FC matrices and associated p-values for Subject 1
figure;
imagesc(FC_Pearson{1});      
axis square;            
colormap jet;           
colorbar;               
caxis([-1 1]);          
title('Functional Connectivity Matrix Subject 1');
xlabel('ROI');
ylabel('ROI');
set(gca, 'FontSize',12);

figure;
imagesc(pval_Pearson{1});      
axis square;            
colormap jet;          
colorbar;               
caxis([0 1]);          
title('FC associated p-values');
xlabel('ROI');
ylabel('ROI');
set(gca, 'FontSize',12);


figure;
imagesc(FC_Partial{1});      
axis square;            
colormap jet;           
colorbar;               
caxis([-1 1]);          
title('Functional Connectivity Matrix Subject 1');
xlabel('ROI');
ylabel('ROI');
set(gca, 'FontSize',12);

figure;
imagesc(pval_Partial{1});      
axis square;            
colormap jet;          
colorbar;               
caxis([0 1]);          
title('FC associated p-values');
xlabel('ROI');
ylabel('ROI');
set(gca, 'FontSize',12);

%% POINT 6: Tresholding e multiple comparison correction

% Bonferroni
nTests = (ROI_valid * (ROI_valid - 1)) / 2;
alpha_corr = 0.05 / nTests;

FC_Pearson_thresh = cell(numSubj, 1);
FC_Partial_thresh = cell(numSubj, 1);

FCz_Pearson_thresh = cell(numSubj, 1);
FCz_Partial_thresh = cell(numSubj, 1);


for i = 1:numSubj

    FCp = FC_Pearson{i};
    pval_p = pval_Pearson{i};
    
    FCpa = FC_Partial{i};
    pval_pa = pval_Partial{i};

    % same p-value
    FCz = FCz_Pearson{i};

    FCz_pa = FCz_pa_Pearson{i};


    % Tresholding
    FCp(pval_p > alpha_corr) = 0;
    FCpa(pval_pa > alpha_corr) = 0;

    FCz(pval_p > alpha_corr) = 0;
    FCz_pa(pval_pa > alpha_corr) = 0;

 
    FC_Pearson_thresh{i} = FCp;
    FC_Partial_thresh{i} = FCpa;

    FCz_Pearson_thresh{i} = FCz;
    FCz_Partial_thresh{i} = FCz_pa;

end

%%
% FC matrices for subject 1
figure;
imagesc(FC_Pearson_thresh{1});      
axis square;            
colormap jet;           
colorbar;               
caxis([-1 1]);          
title('Functional Connectivity Matrix Subject 1');
xlabel('ROI');
ylabel('ROI');
set(gca, 'FontSize',12);

figure;
imagesc(FC_Partial_thresh{1});      
axis square;            
colormap jet;           
colorbar;               
caxis([-1 1]);         
title('Functional Connectivity Matrix Subject 1');
xlabel('ROI');
ylabel('ROI');
set(gca, 'FontSize',12);
%% 7
% Stack of thresholded Pearson FC matrices → 92 x 92 x 22
FCz_stack = cat(3, FCz_Pearson_thresh{:});  
FCzp_stack = cat(3, FCz_Partial_thresh{:});  

FCz_group = mean(FCz_stack, 3); 
FCzp_group = mean(FCzp_stack, 3); 

% back to the correlation domain
FC_post_z = tanh(FCz_group);

% back to the correlation domain (partial)
FC_post_z_partial = tanh(FCzp_group);

% Visualize the matrices
figure;
imagesc(FC_post_z);      
axis square;            
colormap jet;           
colorbar;               
caxis([-1 1]);          
title('Group-Level Functional Connectivity Matrix');
xlabel('ROI');
ylabel('ROI');
set(gca, 'FontSize', 12);

figure;
imagesc(FC_post_z_partial);      
axis square;            
colormap jet;           
colorbar;               
caxis([-1 1]);         
title('Group-Level Partial Functional Connectivity Matrix');
xlabel('ROI');
ylabel('ROI');
set(gca, 'FontSize', 12);


%% Step 7 – Similarity between individual FCs and group-level FC
% Indices of the upper triangular part (excluding the diagonal)
upper_idx = find(triu(ones(ROI_valid), 1)); % triu(...,1) excludes the main diagonal

%% 1) Pearson correlation
corr_vs_group = zeros(numSubj, 1);
vec_group = FC_post_z(upper_idx);

for i = 1:numSubj
    vec_i = FC_Pearson_thresh{i}(upper_idx);
    corr_vs_group(i) = corr(vec_i, vec_group, 'rows', 'complete');
end


%% 2) PARTIAL CORR
 
corr_vs_group_partial = zeros(numSubj, 1);
vec_group_part = FC_post_z_partial(upper_idx);

for i = 1:numSubj
    vec_i_part = FC_Partial_thresh{i}(upper_idx); 
    corr_vs_group_partial(i) = corr(vec_i_part, vec_group_part, 'rows', 'complete');
end

%% Compute and display the mean and standard deviation of the similarity
% between individual and group-level FC matrices, separately for Pearson and Partial correlation

% Pearson FC
mean_corr_pearson = mean(corr_vs_group);
std_corr_pearson  = std(corr_vs_group);

% Partial FC
mean_corr_partial = mean(corr_vs_group_partial);
std_corr_partial  = std(corr_vs_group_partial);


fprintf('Pearson FC: mean = %.3f, std = %.3f\n', mean_corr_pearson, std_corr_pearson);
fprintf('Partial FC: mean = %.3f, std = %.3f\n', mean_corr_partial, std_corr_partial);

figure;
hold on;
plot(1:numSubj, corr_vs_group, 'o-', 'LineWidth', 2, 'DisplayName', 'Pearson');
plot(1:numSubj, corr_vs_group_partial, 'o-', 'LineWidth', 2, 'DisplayName', 'Partial');
xlabel('Subject index');
ylabel('Correlation with group FC');
title('Representativeness of group-level FC');
legend('Location', 'best');
ylim([0 1]);
grid on;
set(gca, 'FontSize', 12);


%% 8
lambda = zeros(numSubj,1);
efficiency = zeros(numSubj,1);

lambda_pa = zeros(numSubj,1);
efficiency_pa = zeros(numSubj,1);

for i = 1:numSubj
    % 1) Pearson FC
    W = FC_Pearson_thresh{i};    
    W(W<0) = 0;
    % Correlation can produce negative values, which may reflect inhibition or anti-correlation.
    % However, graph functions such as efficiency_wei and charpath are not designed to handle negative weights.
  
    D = W;
    ind = D > 0;
    D(ind)  = 1 ./ D(ind);
    D(~ind) = Inf;
    % Set infinite distance between nodes that are not directly connected (where W = 0),
    % since in a graph, unconnected nodes are considered infinitely distant
    % This prevents division by zero or invalid paths during path length computation
    [lambda(i), ~] = charpath(D, 0, 0);
    % Parameters:
    %0: ignore the diagonal (distance from a node to itself)
    %0: exclude Inf values (i.e., do not consider infinite paths)

    efficiency(i) = efficiency_wei(W);

    % 2) Partial FC
    W = FC_Partial_thresh{i};
    W(W<0) = 0;

    D = W;
    ind = D > 0;
    D(ind)  = 1 ./ D(ind);
    D(~ind) = Inf;

    [lambda_pa(i), ~] = charpath(D, 0, 0);
    efficiency_pa(i) = efficiency_wei(W);

end

%% Compute standard deviation of network metrics (CPL and GE) across subjects
% for both Pearson and Partial correlation-based FC matrices

lambda_dev_std_pearson = std(lambda)

lambda_dev_std_partial = std(lambda_pa)


eff_dev_std_pearson = std(efficiency)

eff_dev_std_partial = std(efficiency_pa)


%% 9 – Analysis of inter-subject variability in network metrics
% This section compares Global Efficiency (GE) and Characteristic Path Length (CPL) 
% across subjects, for both Pearson and Partial FC matrices. 
% The goal is to assess whether the distributions of these metrics depend on the FC method,
% and to identify which descriptor is more stable across the population.

%% Plot of network metrics (Global Efficiency and Characteristic Path Length)
% for all subjects and both FC estimation methods (Pearson and Partial)


figure('Name','Global Efficiency - All FC methods');

subplot(2,2,1);
plot(1:numSubj, efficiency, 'o-','LineWidth',2);
xlabel('Subject index'); ylabel('Global Efficiency');
title('E (Pearson FC)');
ylim([-0.1 0.7])
grid on;


subplot(2,2,2);
plot(1:numSubj, efficiency_pa, 'o-','LineWidth',2);
xlabel('Subject index'); ylabel('Global Efficiency');
title('E (Partial FC)');
ylim([-0.1 0.7])
grid on;


subplot(2,2,3);
plot(1:numSubj, lambda, 'o-','LineWidth',2);
xlabel('Subject index'); ylabel('\lambda');
title('\lambda (Pearson FC)');
ylim([1.9 2.7])
grid on;

subplot(2,2,4);
plot(1:numSubj, lambda_pa, 'o-','LineWidth',2);
xlabel('Subject index'); ylabel('\lambda');
title('\lambda (Partial FC)');
ylim([1.9 2.7])
grid on;



%% Comparative plots of Global Efficiency and Characteristic Path Length
% comparison of Pearson and Partial FC methods across subjects


figure
subplot(1,2,1);
plot(1:numSubj, efficiency, 'o-','LineWidth',2);
xlabel('Subject index'); ylabel('Global Efficiency');
title('Global efficiency across subjects');

grid on;

hold on

plot(1:numSubj, efficiency_pa, 'o-','LineWidth',2);
xlabel('Subject index'); ylabel('Global Efficiency');

grid on;
legend('E (Pearson FC)', 'E (Partial FC)')


subplot(1,2,2);

plot(1:numSubj, lambda, 'o-','LineWidth',2);
xlabel('Subject index'); ylabel('\lambda');
title('Characteristic path length across subjects');

grid on;

hold on

plot(1:numSubj, lambda_pa, 'o-','LineWidth',2);
xlabel('Subject index'); ylabel('\lambda');
ylim([1.8 2.7])
grid on;
legend('\lambda (Pearson FC)', '\lambda (Partial FC)')



%% Bar plots of mean and standard deviation for GE and CPL
% Visualization of group-level mean ± standard deviation for Global Efficiency and 
% Characteristic Path Length, comparing Pearson and Partial FC methods


meansGE = [mean(efficiency), mean(efficiency_pa)];
stdsGE = [std(efficiency), std(efficiency_pa)];

figure;
subplot(211)
bar(meansGE)
hold on
errorbar(1:2, meansGE, stdsGE, '.k', 'LineWidth', 2)
set(gca, 'XTickLabel', {'Pearson', 'Partial'})
ylabel('Global Efficiency')
title('GE with variability (mean ± std)')


meansCPL = [mean(lambda), mean(lambda_pa)];
stdsCPL = [std(lambda), std(lambda_pa)];

subplot(212)
bar(meansCPL)
hold on
errorbar(1:2, meansCPL, stdsCPL, '.k', 'LineWidth', 2)
set(gca, 'XTickLabel', {'Pearson', 'Partial'})
ylabel('characteristic path length ')
title('CPL with variability (mean ± std)')

%% Standard deviation of GE and CPL across subjects
% Bar chart comparing inter-subject variability (standard deviation) of Global Efficiency (GE) 
% and Characteristic Path Length (CPL) for Pearson and Partial correlation methods

stds = [
    std(efficiency), std(efficiency_pa);   % GE: [Pearson, Partial]
    std(lambda),     std(lambda_pa)        % CPL: [Pearson, Partial]
];

categories = {'GE', 'CPL'};

figure;
b = bar(stds);
set(gca, 'XTickLabel', categories, 'FontSize', 18)  
legend({'Pearson', 'Partial'}, 'Location', 'northeast', 'FontSize', 18) 
ylabel('Standard Deviation', 'FontSize', 20) 
title('Variability across subjects (std)', 'FontSize', 22)  
grid on;

for j = 1:numel(b)
    xtips = b(j).XEndPoints;
    ytips = b(j).YEndPoints;
    labels = string(num2str(b(j).YData(:), '%.4f'));
    text(xtips, ytips + 0.002, labels, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom', ...
        'FontSize', 18, 'FontWeight', 'bold');  
end

   