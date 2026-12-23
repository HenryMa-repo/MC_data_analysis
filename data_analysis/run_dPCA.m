%% run_dPCA
% Single-session Motion Cloud dPCA. Edit the settings and run this script.
% Uses base MATLAB (tiledlayout graphics). All helpers are in this file.
% At each cumulative figure, enter k separately for V1 and MT in the
% Command Window. Enter 0 or press Return to skip that area's projection.
% After the main effects in each mode, select one additional effect by
% number. The menu repeats until you press Return, enter 0, or exhaust it.
%
% R.A / R.B contain the results for the requested modes. For example:
%   P = R.B.area(1);                         % V1
%   e = P.effects(strcmp({P.effects.name},'dir'));
%   e.decoder(:,1:2)                         % columns in P.unit_rows order
%   e.encoder(:,1:2)                         % matching reconstruction axes
%   e.selected_scores                        % selected dPC x bin x point
%   X = reshape(P.fit_condition_means,numel(P.mu),[]) - P.mu;
%   Z = e.decoder' * X;                      % all fitted dir dPCs, all fit means
% P.components maps global rank to effect and within-effect rank.
% R.B.point_condition and R.B.point_trial_id identify the plotted points.
% R.conditions and R.trials contain the physical stimulus labels.
%
% P.lambda_selected and P.lambda_used distinguish selection from a retry.
% P.cv.loss is candidate x repeat. P.cv.k is group x candidate x repeat.
% P.single_marginal_pct is global dPC rank x source marginalization.
% e.cum_marginal_pct is group rank x source. The signed row sum gives
% e.cum_total_pct. e.cum_effect_pct measures reconstruction of Xg from Xg.
% P.signal stores observed group shares and each requested noise correction.
% M = R.B; M.cv_test_trial_ids holds original trial IDs by condition x repeat.
%
% Method: Kobak et al., eLife 2016, doi:10.7554/eLife.10989.
% The 'matlab' encoder uses the authors' AX decomposition. The 'augmented'
% option solves the rank-constrained loss including both noise and ridge.
% Explained variance always refers to the observed centered condition means.
% See score_components for the upper and lower reconstruction targets.
% The signal estimates are separate diagnostics of residual PSTH noise.

%% User settings
% Choose the recording, response type, fitting windows, and analysis mode.
% Trials are averaged within each complete ori x dir x sf x speed condition.
% After each cumulative plot, enter the number of components to retain for
% V1 and MT separately. Press Return or enter 0 to skip that projection.
session_id = 'RafiL001p0094_g1';
catgt_folder = fullfile('I:\MC_np_data', session_id, ['catgt_' session_id]);
data_file = fullfile(catgt_folder, 'data_runs.mat'); % same layout for shuffled MATs
stim_tag = '[MC_200_3_200isi_frame_hsp]';
data_content = 'raw_sqrt_smoothfr';
% data_content options from processing_to_count_and_fr.m:
%   Counts/rates: raw_count, raw_fr, raw_count_sqrt, raw_smoothfr, raw_sqrt_smoothfr
%   Count z-scores: z_within_trial, z_within_condition, z_across_conditions
%   Smoothed sqrt-FR z-scores: z_sqrt_smoothfr_within_trial,
%       z_sqrt_smoothfr_within_condition, z_sqrt_smoothfr_across_conditions
%   Subtract each trial's time mean: demean_count_within_trial,
%       demean_fr_within_trial, demean_sqrt_smoothfr_within_trial
%   Subtract the condition PSTH at each bin: demean_count_within_t_and_condition,
%       demean_fr_within_t_and_condition, demean_sqrt_smoothfr_within_t_and_condition
%   Subtract the all-trial PSTH at each bin: demean_count_within_t_across_condition,
%       demean_fr_within_t_across_condition, demean_sqrt_smoothfr_within_t_across_condition
%   Demean by trial and scale by pooled condition SD: demean_pooledsd_within_condition
% The selected run's data_fields is the authoritative list.

analysis_mode = 'both';                % 'A' | 'B' | 'both'
time_window_ms = [100 230];            % [start, stop) using bin centers, relative to onset

% Mode A fits responses averaged over the selected time window. The fitted
% axes can also project individual bins to display time-resolved trajectories.
A_fit_window_ms = time_window_ms;      % [] = full recording
A_use_trial_noise = true;              % full simultaneous within-condition noise covariance
A_points = 'condition_mean';           % 'condition_mean' | 'trial'
A_project_each_bin = false;            % false: window-average points; true: fixed-A-axis trajectories
A_projection_window_ms = [];           % when true: [] = all recorded bins, or e.g. [0 250]

% Mode B retains time as a factor and fits one set of axes across all fit
% bins. A snapshot displays the selected fitted bin in those same coordinates.
B_fit_window_ms = [];      % [] = full recording; one fit across all selected bins
B_use_trial_noise = true;
B_points = 'condition_mean';           % 'condition_mean' | 'trial'
B_grouping = 'merge_time';               % 'separate' = 31 groups; 'merge_time' = 16 groups
% 'separate' keeps every main effect and interaction as its own group.
% 'merge_time' combines each stimulus effect S with S x time, giving a
% time-dependent stimulus effect. The pure time effect has its own group.
B_snapshot_ms = [];                    % [] = trajectories; scalar = nearest fitted bin, same axes

% Fit complete condition means on an equal-weight factorial grid. Trial
% order must match across neurons to estimate simultaneous noise covariance.
% For a shuffled input, the fit reflects the shuffled population itself.
encoder_method = 'matlab';             % 'matlab' | 'augmented'
rebalance_noise = true;                % true: equal conditions, false: pooled trials
ridge_lambda = 0;                 % 'auto' | 0 | fixed positive scalar
% The MATLAB scale is (lambda * sum(X(:).^2))^2 on the unnormalized X*X'.
% Both solvers use this scale and the same noise term. A numeric zero turns
% off ridge except for a singular-system retry at lambda = 1e-10.

% CV holds out one whole simultaneous trial per complete condition in each
% repeat, including all its time bins. At least two valid trials are needed.
% The cap applies separately to each group in CV only. The final model keeps
% all estimable dimensions and the interactive projection still uses your k.
cv_max_components_per_group = 20;      % Positive integer or Inf
cv_lambdas = [0, 1e-7 * 1.5.^(0:25)];
cv_num_repeats = 10;
random_seed = 1;                       % Reproducible CV splits and trial pairs

% Signal estimates describe finite-trial noise in the observed mean matrix.
% 'covariance' implements the paper's degrees-of-freedom approximation.
% 'trial_difference' uses simultaneous pairs. 'both' displays and saves both.
% 'none' skips the signal estimates. These settings never change the fit.
signal_variance_method = 'covariance'; % 'covariance' | 'trial_difference' | 'both' | 'none'
trial_difference_repeats = 100;        % Independent pair draws per condition
arrows_per_trajectory = 5;             % Small interior arrows, 0 hides arrows

%% Validate the analysis settings before reading the recording
analysis_mode = validatestring(analysis_mode,{'A','B','both'});
encoder_method = validatestring(encoder_method,{'matlab','augmented'});
signal_variance_method = validatestring(signal_variance_method, ...
    {'covariance','trial_difference','both','none'});
if ischar(ridge_lambda) || isstring(ridge_lambda)
    ridge_lambda = validatestring(ridge_lambda,{'auto'});
else
    validateattributes(ridge_lambda,{'numeric'},{'real','scalar','finite','nonnegative'});
    ridge_lambda = double(ridge_lambda);
end
validateattributes(rebalance_noise,{'logical','numeric'},{'scalar','binary'});
validateattributes(cv_max_components_per_group,{'numeric'},{'scalar','real','positive','nonnan'});
if isfinite(cv_max_components_per_group)
    validateattributes(cv_max_components_per_group,{'numeric'},{'integer'});
end
validateattributes(cv_lambdas,{'numeric'},{'vector','real','finite','nonempty','nonnegative'});
cv_lambdas = double(cv_lambdas(:)');
if any(diff(cv_lambdas)<=0), error('cv_lambdas must be strictly increasing.'); end
validateattributes(cv_num_repeats,{'numeric'},{'integer','positive','scalar','finite'});
validateattributes(trial_difference_repeats,{'numeric'},{'integer','positive','scalar','finite'});
validateattributes(random_seed,{'numeric'},{'integer','nonnegative','scalar','finite','<=',2^32-1});
validateattributes(arrows_per_trajectory,{'numeric'},{'integer','nonnegative','scalar','finite'});
cfg = struct('encoder_method',encoder_method,'rebalance_noise',logical(rebalance_noise), ...
    'ridge_lambda',ridge_lambda,'cv_max_components_per_group',double(cv_max_components_per_group), ...
    'cv_lambdas',cv_lambdas,'cv_num_repeats',double(cv_num_repeats), ...
    'random_seed',double(random_seed),'signal_variance_method',signal_variance_method, ...
    'trial_difference_repeats',double(trial_difference_repeats));
[src, seq] = read_recording(data_file, stim_tag, data_content);

% Store physical stimulus labels and source trial IDs so fitted axes and
% projected points can be matched back to the prepared recording.
R = struct();
R.data_file = char(data_file);
R.stim_tag = char(stim_tag);
R.data_content = char(data_content);
R.factor_names = src.factor_names;
R.factor_levels = src.levels;
R.conditions = src.conditions;
R.trials = src.trials;
R.bin_centers_ms = src.bin_ms;
R.area_names = src.area_names;
R.ridge_lambda = ridge_lambda;
R.settings = cfg;
R.arrows_per_trajectory = arrows_per_trajectory;
fprintf('\n%s | %s | %d full conditions | %d input trials\n', ...
    R.stim_tag, R.data_content, height(R.conditions), height(R.trials));

%% Fit, show all components, then select and plot one effect at a time
modes = {analysis_mode};
if strcmp(analysis_mode,'both'), modes = {'A','B'}; end
for imode = 1:numel(modes)
    mode = modes{imode};
    window_average = strcmp(mode,'A');
    % Resolve mode-specific fitting and display options before preparing data.
    if window_average
        fit_window = A_fit_window_ms;
        use_noise = A_use_trial_noise;
        points = A_points;
        grouping = 'separate';
        validateattributes(A_project_each_bin, {'logical','numeric'}, {'scalar','binary'});
    else
        fit_window = B_fit_window_ms;
        use_noise = B_use_trial_noise;
        points = B_points;
        grouping = validatestring(B_grouping, {'separate','merge_time'});
    end
    validateattributes(use_noise, {'logical','numeric'}, {'scalar','binary'});
    points = validatestring(points, {'condition_mean','trial'});
    [fit_bins, fit_window] = select_bins(src, fit_window);
    proj_bins = fit_bins;
    average_projection = window_average && ~A_project_each_bin;
    % Display bins may cover an A trajectory or a single B snapshot. Fitting
    % always uses fit_bins, and every projection uses the resulting fixed axes.
    if window_average && A_project_each_bin
        proj_bins = select_bins(src, A_projection_window_ms);
    elseif ~window_average && ~isempty(B_snapshot_ms)
        validateattributes(B_snapshot_ms, {'numeric'}, {'scalar','real','finite'});
        if B_snapshot_ms < fit_window(1) || B_snapshot_ms >= fit_window(2)
            error('B_snapshot_ms must be inside the B fit window [%g, %g) ms.', fit_window);
        end
        [~, nearest] = min(abs(src.bin_ms(fit_bins)-B_snapshot_ms));
        proj_bins = fit_bins(nearest);
    end

    % Keep trials intact across neurons, bins and areas. Group membership
    % after filtering is used by the final fit, CV and paired noise draws.
    [trial_data,by_condition,valid] = fit_inputs(src,seq,fit_bins,window_average);
    n_trials = cellfun(@numel,by_condition);
    plan = sampling_plan(by_condition,cfg);
    M = struct();
    M.mode = mode;
    M.grouping = grouping;
    M.use_trial_noise = logical(use_noise);
    M.encoder_method = cfg.encoder_method;
    M.rebalance_noise = cfg.rebalance_noise;
    M.fit_window_ms = fit_window;
    M.fit_bins = fit_bins;
    M.fit_bin_centers_ms = src.bin_ms(fit_bins);
    M.fit_trial_rows = find(valid);
    M.excluded_trial_ids = src.trials.trial_id(~valid);
    M.n_trials_by_condition = n_trials;
    M.noise_condition_ids = find(use_noise & n_trials>0);
    M.points = points;
    M.projection_bins = proj_bins;
    M.projection_is_window_average = average_projection;
    M.projection_time_ms = src.bin_ms(proj_bins);
    if average_projection, M.projection_time_ms = []; end
    % Rows identify complete conditions. Columns identify independent draws.
    M.cv_test_trial_ids = trial_ids(src,plan.test);
    M.difference_trial_ids_1 = trial_ids(src,plan.first);
    M.difference_trial_ids_2 = trial_ids(src,plan.second);
    fprintf('\nMode %s | [%g, %g) ms | %d fit bins | %d valid trials | noise %d | %s\n', ...
        mode,fit_window,numel(fit_bins),nnz(valid),use_noise,encoder_method);
    if use_noise && strcmp(ridge_lambda,'auto') && any(n_trials==2)
        warning('run_dPCA:OneTrainingTrial', ...
            ['%d conditions have only two trials. Their single training trial ' ...
             'has zero empirical residual in each CV split.'],nnz(n_trials==2));
    end
    if (use_noise || plan.covariance) && any(n_trials==1)
        warning('run_dPCA:Singleton','%d conditions have zero residual with n = 1.',nnz(n_trials==1));
    end

    % Use the actual level counts in this recording. A has no time factor.
    axes_names = src.factor_names;
    grid_size = src.grid_size;
    if ~window_average
        axes_names{end+1} = 'time';
        grid_size(end+1) = numel(fit_bins);
    end
    groups = make_groups(axes_names,grouping);
    [groups,design] = contrast_design(groups,grid_size);
    M.groups = groups;
    M.grid_size = grid_size;
    M.group_colors = group_colors(groups);
    psth = zeros(numel(src.unit_rows),numel(n_trials),size(trial_data,2));
    % Reuse the same trial indices for both areas but tune each separately.
    for a = 1:2
        rows = src.area_rows{a};
        P = fit_area(trial_data(rows,:,:),by_condition,plan,design,groups, ...
            cfg,logical(use_noise),src.area_names{a});
        P.unit_rows = src.unit_rows(rows);
        M.area(a) = P;
        if ~isempty(rows), psth(rows,:,:) = P.fit_condition_means; end
        fprintf('  %s: %d neurons, %d components in %d groups, lambda = %.5g\n', ...
            P.name,numel(rows),height(P.components),numel(groups),P.lambda_used);
    end
    clear trial_data by_condition plan;
    caption = sprintf('%s | %s | %s | fit [%g, %g) ms | %s | noise %d | rebalance %d', ...
        mode,R.data_content,grouping,fit_window,encoder_method,use_noise,rebalance_noise);
    M.figures.cross_validation = plot_cv(M.area,caption);
    M.figures.global_variance = plot_global(M.area,groups,M.group_colors,caption,false);
    M.figures.global_breakdown = plot_global(M.area,groups,M.group_colors,caption,true);
    M.figures.signal_variance = plot_signal(M.area,groups,M.group_colors,caption);
    drawnow;
    [view_means, M.point_condition, M.point_trial_id, M.projection_n_trials] = ...
        projection_input(src, seq, M, psth);
    clear psth;
    main_effects = {'dir','ori','sf','speed'};
    if ~window_average, main_effects{end+1} = 'time'; end
    % Keep the original main-effect order. Offer the other fitted groups
    % only if at least one area has a decoder for that group.
    [~,pending] = ismember(main_effects,{groups.name});
    remaining = setdiff(1:numel(groups),pending,'stable');
    has_axes = arrayfun(@(e) ~isempty(e.decoder),M.area(1).effects) | ...
               arrayfun(@(e) ~isempty(e.decoder),M.area(2).effects);
    remaining = remaining(has_axes(remaining));
    while ~isempty(pending) || ~isempty(remaining)
        if ~isempty(pending)
            g = pending(1);
            pending(1) = [];
        else
            choice = ask_other_effect(mode,groups,remaining);
            if choice==0, break; end
            g = remaining(choice);
            remaining(choice) = [];  % Show each group once per mode.
        end

        % Use the same fitted decoders and projection data for all effects.
        name = groups(g).name;
        M.figures.cumulative.(name) = plot_cumulative(M.area,g,groups,M.group_colors,caption);
        drawnow;
        k = zeros(1,2);
        for a = 1:2
            E = M.area(a).effects(g);
            k(a) = ask_dimensions(mode, M.area(a).name, E.label, size(E.decoder,2));
            M.area(a).effects(g).selected_k = k(a);
        end
        if any(k)
            scores = project_effect(src, seq, M, view_means, g, k);
            for a = 1:2, M.area(a).effects(g).selected_scores = scores{a}; end
            M.figures.projection.(name) = plot_projection(src, M, groups(g), scores, k, ...
                arrows_per_trajectory, caption);
            drawnow;
        else
            M.figures.projection.(name) = [];
        end
    end
    % Keep separate A/B results, including fitted matrices and figure handles.
    R.(mode) = M;
    clear M P E view_means scores;
end
clear seq src;
fprintf('\nDone. Results and figure handles are in R.\n');

%% Data access
function [src, seq] = read_recording(file, tag, response)
% Load the requested prepared response and map its retained trials and neurons
% onto a complete factorial stimulus grid with explicit physical labels.
file = char(file); tag = char(tag); response = char(response);
if ~isfile(file), error('Cannot find %s. Set data_file to the prepared MAT file.',file); end
S = load(file,'data_runs');
if ~isfield(S,'data_runs') || ~iscell(S.data_runs), error('Expected cell array data_runs in %s.',file); end
tags = cellfun(@(r) r.stim_tag, S.data_runs,'UniformOutput',false);
match = find(strcmp(tag,tags));
if numel(match) ~= 1, error('Expected one run for %s. Available: %s',tag,strjoin(tags,', ')); end
run = S.data_runs{match}; clear S;
if ~isfield(run,response) || ~any(strcmp(run.data_fields,response))
    error('Unknown data_content "%s" for %s. Available: %s',response,tag,strjoin(run.data_fields,', '));
end
seq = run.(response);
if isempty(seq), error('No retained trials for %s.',response); end
% Resolve area sizes for this response, since preprocessing can retain a
% different subset of neurons for different data_content values.
sizes = response_group_sizes(run,response);
area_per_row = repelem(reshape(run.group_name,1,[]),sizes);
src.area_names = {'V1','MT'};
src.unit_rows = find(strcmpi(area_per_row,'V1') | strcmpi(area_per_row,'MT'));
src.unit_rows = src.unit_rows(:);
if isempty(src.unit_rows), error('No V1 or MT units in this response.'); end
for a = 1:2
    src.area_rows{a} = find(strcmpi(area_per_row(src.unit_rows),src.area_names{a}));
end
% Convert recording times to milliseconds and check that each response uses
% the same neuron-by-bin layout as its metadata.
src.bin_ms = 1000*double(run.bin_centers(:));
src.edges_ms = 1000*double(run.bin_edges(:));
if isempty(src.bin_ms) || numel(src.edges_ms) ~= numel(src.bin_ms)+1 || ...
        any(~isfinite(src.edges_ms)) || any(~isfinite(src.bin_ms)) || any(diff(src.edges_ms)<=0) || ...
        any(src.bin_ms<=src.edges_ms(1:end-1) | src.bin_ms>=src.edges_ms(2:end))
    error('Invalid bin_edges/bin_centers for %s.',tag);
end
shape = [numel(area_per_row) numel(src.bin_ms)];
for t = 1:numel(seq)
    if ~isequal(size(seq(t).y),shape) || ~isreal(seq(t).y)
        error('Trial entry %d: expected a real unit-by-bin matrix of size %d x %d.',t,shape);
    end
end
% trialId refers to the original trial list. Use it to recover condition
% labels after response-specific filtering of trials.
trial_id = reshape([seq.trialId],[],1);
validateattributes(trial_id, {'numeric'}, {'integer','positive','finite','<=',numel(run.condition_index_per_trial_full)});
if numel(trial_id)~=numel(seq) || numel(unique(trial_id))~=numel(seq), error('Invalid or duplicate trialId.'); end
source_condition = reshape(run.condition_index_per_trial_full(trial_id),[],1);
defs = run.conditions_full;
validateattributes(source_condition, {'numeric'}, {'integer','positive','finite','<=',numel(defs)});
src.factor_names = {'ori','dir','sf','speed'};
if ~all(isfield(defs,src.factor_names)), error('conditions_full must contain ori, dir, sf and speed.'); end
% Derive sorted factor levels from the stored physical stimulus values.
% Each retained trial is then assigned to one Cartesian-grid condition.
labels = zeros(numel(defs),4);
subs = zeros(size(labels));
for j = 1:4
    field = src.factor_names{j};
    values = arrayfun(@(c) double(c.(field)), defs(:));
    validateattributes(values, {'numeric'},{'vector','real','finite','numel',numel(defs)});
    labels(:,j) = values(:);
    [src.levels{j},~,subs(:,j)] = unique(labels(:,j));
end
src.grid_size = cellfun(@numel,src.levels);
% MATLAB column-major grid: ori varies fastest, then dir, sf, speed.
stride = [1 cumprod(src.grid_size(1:end-1))];
condition = 1 + (subs(source_condition,:)-1)*stride(:);
grid = cell(1,4); [grid{:}] = ndgrid(src.levels{:});
grid = cellfun(@(v) v(:),grid,'UniformOutput',false);
src.conditions = array2table([grid{:}], 'VariableNames',src.factor_names);
src.conditions.n_input_trials = accumarray(condition,1,[height(src.conditions),1]);
check_complete(src.conditions,src.conditions.n_input_trials,'in the selected response');
src.trials = [table(trial_id,source_condition,condition), ...
    array2table(labels(source_condition,:),'VariableNames',src.factor_names)];
src.by_condition = accumarray(condition,(1:numel(seq))',[],@(idx) {idx});
end

function sizes = response_group_sizes(run,field)
% The upstream preparer supports response-specific neuron deletion (strategy 6).
key = [field '_groupd'];
if isfield(run,key)
    sizes = run.(key);
elseif isfield(run,'response_details') && isfield(run.response_details,field) && ...
        isfield(run.response_details.(field),'groupd')
    sizes = run.response_details.(field).groupd;
elseif isfield(run,'groupd')
    sizes = run.groupd;
else
    error('Missing groupd for %s.',field);
end
validateattributes(sizes,{'numeric'},{'vector','integer','finite','nonnegative','numel',numel(run.group_name)});
sizes = reshape(double(sizes),1,[]);
end

function check_complete(conditions,counts,context)
% A complete factorial grid supplies every mean needed by marginalization.
% Report the first missing physical stimulus combination for diagnosis.
missing = find(counts==0);
if ~isempty(missing)
    c = conditions(missing(1),:);
    error(['%d full conditions are empty %s. First: ori=%g, dir=%g, sf=%g, speed=%g. ' ...
        'Full factorial marginalization requires a mean for every combination.'], ...
        numel(missing),context,c.ori,c.dir,c.sf,c.speed);
end
end

function [bins,window] = select_bins(src,window)
% Select bin centers in [start, stop), with a floating-point tolerance at the
% boundaries. An empty setting uses the full recorded interval.
if isempty(window), window = src.edges_ms([1 end]); end
validateattributes(window,{'numeric'},{'vector','numel',2,'finite','real','increasing'});
window = reshape(double(window),1,2);
tol = 32*eps(max([1;abs(src.edges_ms)]));
if window(1)<src.edges_ms(1)-tol || window(2)>src.edges_ms(end)+tol
    error('Window [%g, %g) ms is outside the recording [%g, %g] ms.',window,src.edges_ms([1 end]));
end
bins = find(src.bin_ms>=window(1)-tol & src.bin_ms<window(2)-tol);
if isempty(bins), error('No bin centers in [%g, %g) ms.',window); end
end

%% Simultaneous trials and noise covariance
function [Y,by_condition,valid] = fit_inputs(src,seq,bins,average_time)
% Y(:,t,r) is a simultaneous population vector. Reject a trial for both
% areas if any selected response in the fit window is nonfinite. For A,
% average each trial in time first, preserving all within-trial correlations.
nt = numel(bins);
if average_time, nt = 1; end
Y = zeros(numel(src.unit_rows),nt,numel(seq));
valid = false(numel(seq),1);
for r = 1:numel(seq)
    y = double(seq(r).y(src.unit_rows,bins));
    if ~all(isfinite(y(:))), continue; end
    if average_time, y = mean(y,2); end
    valid(r) = true;
    Y(:,:,r) = y;
end
by_condition = src.by_condition(:);
for c = 1:numel(by_condition)
    ids = by_condition{c};
    by_condition{c} = reshape(ids(valid(ids)),[],1);
end
check_complete(src.conditions,cellfun(@numel,by_condition),'after filtering fit-window data');
if ~all(valid)
    warning('run_dPCA:Nonfinite','Omitted %d trials. See excluded_trial_ids.',nnz(~valid));
end
end

function ids = trial_ids(src,rows)
ids = reshape(src.trials.trial_id(rows(:)),size(rows));
end

function plan = sampling_plan(by_condition,cfg)
% Use separate random streams so changing a signal display option never
% changes CV folds. A draw is a physical trial for all neurons and bins.
counts = cellfun(@numel,by_condition(:));
nc = numel(counts);
plan = struct('counts',counts,'test',zeros(nc,0),'first',zeros(nc,0), ...
    'second',zeros(nc,0),'covariance',any(strcmp(cfg.signal_variance_method,{'covariance','both'})));
auto = strcmp(cfg.ridge_lambda,'auto');
pairs = any(strcmp(cfg.signal_variance_method,{'trial_difference','both'}));
bad = find(counts<2,1);
if auto && ~isempty(bad)
    error('dPCA:tooFewTrials1', ...
        'Automatic CV requires at least two valid trials per condition. Condition %d has %d.',bad,counts(bad));
elseif pairs && ~isempty(bad)
    error('run_dPCA:TooFewForPairs', ...
        'Trial differences require two valid trials. Condition %d has %d.',bad,counts(bad));
end
if auto
    stream = RandStream('mt19937ar','Seed',cfg.random_seed);
    plan.test = zeros(nc,cfg.cv_num_repeats);
    for c = 1:nc
        pick = randi(stream,counts(c),1,cfg.cv_num_repeats);
        plan.test(c,:) = reshape(by_condition{c}(pick),1,[]);
    end
end
if pairs
    stream = RandStream('mt19937ar','Seed',mod(cfg.random_seed+1,2^32));
    plan.first = zeros(nc,cfg.trial_difference_repeats);
    plan.second = zeros(size(plan.first));
    for c = 1:nc
        % Uniform ordered pairs without replacement within a draw.
        i = randi(stream,counts(c),1,cfg.trial_difference_repeats);
        j = randi(stream,counts(c)-1,1,cfg.trial_difference_repeats);
        j = j + (j>=i);
        plan.first(c,:) = reshape(by_condition{c}(i),1,[]);
        plan.second(c,:) = reshape(by_condition{c}(j),1,[]);
    end
end
end

function [means,C] = trial_statistics(Y,by_condition,held,need_noise,rebalance)
% The same routine handles a full fit and a training split. Never use the
% held trial in the training mean, residuals or covariance.
% U_ct contains the residual vectors for condition c at bin t. With L=C*T:
% balanced = sum_ct (U_ct*U_ct'/n_c) / L
% pooled   = sum_ct (U_ct*U_ct') / (T*sum_c n_c)
% Both use empirical divisors n_c. Only the noise term changes weights.
% A singleton has zero residual and still contributes to the denominator.
n = size(Y,1); nt = size(Y,2); nc = numel(by_condition);
means = zeros(n,nc,nt);
C = zeros(n,n);
if need_noise
    nr = sum(cellfun(@numel,by_condition))-numel(held);
    U = zeros(n,nt,nr);
    offset = 0;
end
for c = 1:nc
    idx = by_condition{c};
    if ~isempty(held), idx(idx==held(c)) = []; end
    m = numel(idx);
    block = Y(:,:,idx);
    center = mean(block,3);
    means(:,c,:) = reshape(center,n,1,nt);
    if need_noise
        residual = block-center;
        if rebalance, residual = residual./sqrt(m); end
        U(:,:,offset+(1:m)) = residual;
        offset = offset+m;
    end
end
if need_noise
    U = reshape(U,n,nt*nr);
    if rebalance, divisor = nt*nc; else, divisor = nt*nr; end
    C = (U*U')/divisor;
    C = (C+C')/2;
end
end

function groups = make_groups(axis_names,grouping)
% Each nonempty subset of factors defines a main effect or interaction.
% keep marks dimensions retained when averaging the data. contrast marks
% dimensions along which lower-order means are removed to isolate the effect.
% In a merged group, retaining time and contrasting only the stimulus factors
% gives exactly X_S + X_(S x time).
naxes = numel(axis_names);
merged = strcmp(grouping,'merge_time');
nmasks = 2^(naxes-double(merged))-1;
groups = repmat(struct('name','','label','','keep',[],'contrast',[]),nmasks+double(merged),1);
for mask = 1:nmasks
    active = logical(bitget(mask,1:naxes));
    name = strjoin(axis_names(active),'_x_');
    label = strjoin(axis_names(active),' x ');
    keep = active;
    if merged
        keep(end) = true;
        label = [label ' + ' label ' x time'];
    end
    groups(mask) = struct('name',name,'label',label,'keep',keep,'contrast',active);
end
if merged
    % Add the condition-independent time effect alongside the merged groups.
    t = false(1,naxes); t(end) = true;
    groups(end) = struct('name','time','label','time','keep',t,'contrast',t);
end
end

function [groups,D] = contrast_design(groups,grid)
% Use an orthogonal basis along each experimental axis. Row 1 is the mean,
% rows 2:end are Helmert contrasts. This is equivalent to averaging over
% omitted factors and subtracting lower-order effects on the complete grid.
% It avoids making a full-size copy of X for every marginalization.
D.grid = grid;
D.L = prod(grid);
D.basis = cell(1,numel(grid));
is_contrast = false(numel(grid),D.L);
stride = 1;
for j = 1:numel(grid)
    m = grid(j);
    Q = zeros(m,m);
    Q(1,:) = 1/sqrt(m);
    for k = 1:m-1
        Q(k+1,1:k+1) = [ones(1,k) -k]/sqrt(k*(k+1));
    end
    D.basis{j} = Q;
    is_contrast(j,:) = mod(floor((0:D.L-1)/stride),m)>0;
    stride = stride*m;
end
D.cols = cell(numel(groups),1);
allocation = zeros(1,D.L);
for g = 1:numel(groups)
    % A merged time dimension can be either the mean or a contrast.
    spec = groups(g);
    match = all(is_contrast(spec.contrast,:),1) & ~any(is_contrast(~spec.keep,:),1);
    D.cols{g} = find(match);
    groups(g).dof = nnz(match);
    allocation(match) = allocation(match)+1;
end
assert(allocation(1)==0 && all(allocation(2:end)==1),'Invalid factorial partition.');
D.dof = reshape([groups.dof],[],1);
end

function Z = contrasts(X,D)
% Transform columns in MATLAB grid order, with ori varying fastest.
% Orthogonality preserves Frobenius norms, inner products and cross-products.
n = size(X,1);
Z = reshape(X,n,D.L);
stride = n;
for j = 1:numel(D.grid)
    m = D.grid(j);
    if m==1, continue; end
    temp = permute(reshape(Z,stride,m,[]),[2 1 3]);
    temp = D.basis{j}*reshape(temp,m,[]);
    Z = reshape(permute(reshape(temp,m,stride,[]),[2 1 3]),n,D.L);
    stride = stride*m;
end
Z(:,1) = 0;                             % the centered grand mean
end

function [X,mu] = centered(means)
X = reshape(means,size(means,1),[]);
mu = mean(X,2);
X = X-mu;
end

function fit = prepare_fit(X,Xtest,noise,D,method,peak)
% Prepare once per split. All lambda candidates use the same trial draws,
% training covariance, means and test data. All scatter matrices below are
% unnormalized. The MATLAB Cnoise scale is L times the mean trial covariance.
n = size(X,1); ng = numel(D.cols);
fit.n = n;
fit.method = method;
fit.G = X*X';
fit.Cnoise = D.L*noise;
fit.S = sum(X(:).^2);
fit.tol = 32*sqrt(n*D.L)*eps(peak);
fit.dof = D.dof;
fit.ss = zeros(ng,1);
fit.basis = cell(ng,1);
fit.range = cell(ng,1);
fit.marginal = cell(ng,1);
fit.cross = cell(ng,1);
fit.testG = [];
if strcmp(method,'matlab')
    % A*Lx has the same left singular vectors as A*X for Lx*Lx' = X*X'.
    [~,R] = qr(X',0);
    fit.Lx = R';
end
Z = contrasts(X,D);
is_cv = ~isempty(Xtest);
if is_cv
    Ztest = contrasts(Xtest,D);
    fit.testG = Xtest*Xtest';
end
blocks = cell(ng,1);
offset = 0;
for g = 1:ng
    idx = D.cols{g};
    Y = Z(:,idx);
    fit.ss(g) = sum(Y(:).^2);
    % On an equal-weight factorial grid, Xg*X' = Xg*Xg' = Y*Y'.
    % Reduce the row count of every solve to at most min(n,dof). For
    % fewer contrasts than neurons, the fitted outputs lie in span(Y).
    if ~is_cv, fit.marginal{g} = Y*Y'; end
    if sqrt(fit.ss(g))<=fit.tol
        blocks{g} = zeros(0,n);
        continue
    end
    if size(Y,2)<n
        [Q,R] = qr(Y,0);
        fit.basis{g} = Q;
        blocks{g} = R*Y';
        if is_cv, fit.cross{g} = R*Ztest(:,idx)'; end
    else
        blocks{g} = Y*Y';
        if is_cv, fit.cross{g} = Y*Ztest(:,idx)'; end
    end
    nr = size(blocks{g},1);
    fit.range{g} = offset+(1:nr);
    offset = offset+nr;
end
fit.rhs = vertcat(blocks{:});
end

function [map,factor,used,retried] = solve_maps(fit,lambda)
% Solve all groups by one right division with the same denominator. The
% ridge scale follows dpca.m exactly: S=sum(X(:).^2), mu=(lambda*S)^2.
% A zero target has no component and needs no inverse.
used = lambda; retried = false;
map = fit.rhs;
factor = [];
if isempty(map), return; end
old1 = warning('error','MATLAB:singularMatrix');
restore1 = onCleanup(@() warning(old1)); %#ok<NASGU>
old2 = warning('error','MATLAB:nearlySingularMatrix');
restore2 = onCleanup(@() warning(old2)); %#ok<NASGU>
for attempt = 1:2
    H = fit.G + fit.Cnoise + (used*fit.S)^2*eye(fit.n);
    H = (H+H')/2;
    if ~all(isfinite(H(:))), error('Nonfinite scatter matrix or ridge penalty.'); end
    try
        map = fit.rhs/H;
        if strcmp(fit.method,'matlab')
            % Authors' encoder step: leading left singular vectors of A*X.
            factor = fit.Lx;
        else
            % Full augmentation: [A*X, A*Cnoise^(1/2), lambda*S*A].
            % Using H = factor*factor' gives the same output scatter matrix
            % without explicitly building synthetic observation columns.
            [factor,flag] = chol(H,'lower');
            if flag~=0
                error('run_dPCA:Factorization','The augmented matrix is not positive definite.');
            end
        end
        if ~all(isfinite(map(:))), error('run_dPCA:InvalidMap','Nonfinite decoder solution.'); end
        return
    catch err
        if ~any(strcmp(err.identifier,{'MATLAB:singularMatrix','MATLAB:nearlySingularMatrix', ...
                'run_dPCA:Factorization','run_dPCA:InvalidMap'}))
            rethrow(err);
        end
        if attempt==2
            error('run_dPCA:SingularRetry', ...
                'Solve failed after the authors'' lambda = 1e-10 retry (requested %.6g). %s',lambda,err.message);
        end
        used = 1e-10;
        retried = true;
    end
end
end

function [V,W] = fit_axes(fit,g,map,factor,cap)
% V contains encoder columns in the compact output basis. W contains
% decoder columns in neuron space. CV truncates before any display sorting.
idx = fit.range{g};
V = []; W = zeros(fit.n,0);
if isempty(idx), return; end
A = map(idx,:);
Y = A*factor;
% Use an economy SVD to avoid squaring the condition number when estimating
% the numerical rank. The rank cap only applies to the current CV split.
[U,S,~] = svd(Y,'econ');
k = min(size(S));
s = diag(S(1:k,1:k));
threshold = max(fit.tol,max(size(Y))*eps(s(1)));
k = min([nnz(s>threshold),fit.dof(g),cap]);
V = U(:,1:k);
W = A'*V;
end

function cv = optimize_lambda(Y,by_condition,plan,D,cfg,use_noise,area)
% MATLAB 'training' loss: apply the training decoders to the FULL held-out
% response and compare with each training marginalization. Center the two
% matrices separately. A uses a trial's window mean as its single time point.
% B holds out each trial's entire sequence and keeps its time alignment.
lambdas = cfg.cv_lambdas;
nr = size(plan.test,2); nl = numel(lambdas); ng = numel(D.cols);
cv = struct('lambdas',lambdas,'loss',nan(nl,nr),'lambda_used',nan(nl,nr), ...
    'retried',false(nl,nr),'k',zeros(ng,nl,nr),'loss_by_group',nan(ng,nl,nr), ...
    'training_total_ss',nan(1,nr),'method','training','cap',cfg.cv_max_components_per_group);
for rep = 1:nr
    held = plan.test(:,rep);
    [means,C] = trial_statistics(Y,by_condition,held,use_noise,cfg.rebalance_noise);
    X = centered(means);
    Xtest = centered(permute(Y(:,:,held),[1 3 2]));
    fit = prepare_fit(X,Xtest,C,D,cfg.encoder_method,max(abs(means(:))));
    if sqrt(fit.S)<=fit.tol || isempty(fit.rhs)
        error('run_dPCA:EmptyCV','%s CV split %d has zero training variance. Use a fixed lambda.',area,rep);
    end
    cv.training_total_ss(rep) = fit.S;
    for j = 1:nl
        [map,factor,actual,retry] = solve_maps(fit,lambdas(j));
        cv.lambda_used(j,rep) = actual;
        cv.retried(j,rep) = retry;
        sse = fit.ss;
        for g = 1:ng
            [V,W] = fit_axes(fit,g,map,factor,cfg.cv_max_components_per_group);
            if isempty(W), continue; end
            cv.k(g,j,rep) = size(W,2);
            % SSE = ||Xtrain_g||^2 - 2<F*W'*Xtest,Xtrain_g> + ||W'*Xtest||^2.
            % Orthogonal contrasts let the cross term use the matching
            % block. The last term must still use ALL test observations.
            cross = sum(sum(V.*(fit.cross{g}*W)));
            prediction = sum(sum(W.*(fit.testG*W)));
            sse(g) = sse(g)-2*cross+prediction;
        end
        if any(~isfinite(sse)) || any(sse < -1e-8*fit.S)
            error('Invalid reconstruction error in %s, split %d, lambda %.6g.',area,rep,lambdas(j));
        end
        % Only cancel roundoff in squared error. Signed EV is never clipped.
        cv.loss_by_group(:,j,rep) = max(sse,0)/fit.S;
        cv.loss(j,rep) = sum(cv.loss_by_group(:,j,rep));
    end
    fprintf('  %s CV %d/%d, best split error %.4g\n',area,rep,nr,min(cv.loss(:,rep)));
end
cv.mean_loss = mean(cv.loss,2);
[~,cv.best_index] = min(cv.mean_loss);
cv.best_lambda = lambdas(cv.best_index);
if any(cv.retried(:))
    warning('run_dPCA:CVRetry','%s used the 1e-10 retry in %d CV solves. See cv.lambda_used.', ...
        area,nnz(cv.retried));
end
end

function P = fit_area(Y,by_condition,plan,D,groups,cfg,use_noise,area)
% Fit one population. Signal estimation can use a measured noise covariance
% even when its contribution to the decoder fit is explicitly disabled.
n = size(Y,1);
P.name = area;
P.encoder_method = cfg.encoder_method;
P.rebalance_noise = cfg.rebalance_noise;
P.use_trial_noise = use_noise;
P.lambda_requested = cfg.ridge_lambda;
P.lambda_selected = NaN;
P.lambda_used = NaN;
P.lambda_retried = false;
P.cv = [];
P.ridge_diagonal = 0;                    % on the mean-covariance scale
P.ridge_scatter = 0;                     % on the X*X' scale in dpca.m
P.mu = zeros(n,1);
P.fit_condition_means = zeros(n,numel(by_condition),size(Y,2));
P.noise_covariance = zeros(n,n);         % measured single-trial covariance
P.Cnoise = zeros(n,n);                   % matrix actually added to X*X'
P.total_mean_variance = 0;
P.total_ss = 0;
P.effect_ss = zeros(numel(groups),1);
P.signal = [];
P.effects = empty_effects(groups,n);
if n>0
    [means,C] = trial_statistics(Y,by_condition,[],use_noise || plan.covariance,cfg.rebalance_noise);
    [X,P.mu] = centered(means);
    P.fit_condition_means = means;
    P.noise_covariance = C;
    P.Cnoise = D.L*double(use_noise)*C;
    P.total_ss = sum(X(:).^2);
    P.total_mean_variance = P.total_ss/D.L;
    peak = max(abs(Y(:)));
    if ~isfinite(P.total_ss) || ~all(isfinite(C(:)))
        error('Nonfinite scatter for %s. Check the scale of the input data.',area);
    end
    if sqrt(P.total_ss)>32*sqrt(n*D.L)*eps(peak)
        if strcmp(cfg.ridge_lambda,'auto')
            P.cv = optimize_lambda(Y,by_condition,plan,D,cfg,use_noise,area);
            P.lambda_selected = P.cv.best_lambda;
        else
            P.lambda_selected = cfg.ridge_lambda;
        end
        % Refit from every valid trial, with the selected scalar shared by
        % all groups in this area. A and B have separate training matrices.
        fit = prepare_fit(X,[],double(use_noise)*C,D,cfg.encoder_method,peak);
        P.effect_ss = fit.ss;
        [map,factor,P.lambda_used,P.lambda_retried] = solve_maps(fit,P.lambda_selected);
        if P.lambda_retried
            warning('run_dPCA:Retry','%s final fit used lambda = 1e-10 instead of %.6g.', ...
                area,P.lambda_selected);
        end
        P.ridge_scatter = (P.lambda_used*fit.S)^2;
        P.ridge_diagonal = P.ridge_scatter/D.L;
        P.effects = score_components(P.effects,fit,map,factor,D.L);
        P.signal = estimate_signal(Y,plan,D,cfg,P);
    else
        warning('run_dPCA:NoVariation','%s has no resolvable condition-mean variance. Skipping its fit.',area);
    end
end
P = rank_components(P,groups);
end

function effects = empty_effects(groups,n)
ng = numel(groups);
E = struct('name','','label','','encoder',zeros(n,0),'decoder',zeros(n,0), ...
    'effect_trace',0,'single_total_pct',zeros(0,1),'single_marginal_pct',zeros(0,ng), ...
    'cum_total_pct',zeros(0,1),'cum_marginal_pct',zeros(0,ng),'cum_effect_pct',zeros(0,1), ...
    'global_rank',zeros(0,1),'selected_k',0,'selected_scores',[]);
effects = repmat(E,ng,1);
for g = 1:ng
    effects(g).name = groups(g).name;
    effects(g).label = groups(g).label;
end
end

function effects = score_components(effects,fit,map,factor,L)
% For one unit encoder f and decoder w, the reduction in squared error
% on input AND target Xh is (2*f-w)'*(Xh*Xh')*w. Each signed contribution
% uses the total observed sum of squares, as in dpca_explainedVariance.m.
% A group can contribute negatively. Keep those values in every output.
ng = numel(effects);
for g = 1:ng
    effects(g).effect_trace = fit.ss(g)/L;
    [F,W] = fit_axes(fit,g,map,factor,Inf);
    if isempty(W), continue; end
    if ~isempty(fit.basis{g}), F = fit.basis{g}*F; end
    % Flip each pair together, following the MATLAB encoder sign convention.
    flip = sum(sign(F),1)<0;
    F(:,flip) = -F(:,flip);
    W(:,flip) = -W(:,flip);
    gain = zeros(size(W,2),ng);
    for h = 1:ng
        gain(:,h) = sum((2*F-W).*(fit.marginal{h}*W),1)';
    end
    total = sum((2*F-W).*(fit.G*W),1)';
    if any(abs(sum(gain,2)-total)>1e-8*fit.S)
        error('Signed contributions failed to reconstruct the total for group %d.',g);
    end
    [total,order] = sort(total,'descend');
    gain = gain(order,:);
    effects(g).encoder = F(:,order);
    effects(g).decoder = W(:,order);
    effects(g).single_total_pct = 100*total/fit.S;
    effects(g).single_marginal_pct = 100*gain/fit.S;
    % J denotes the first k components of group g and M = F_J*W_J'.
    % Upper: 100*(1 - ||X-M*X||_F^2 / ||X||_F^2), split by source h.
    % Lower: 100*(1 - ||Xg-M*Xg||_F^2 / ||Xg||_F^2). Both input and
    % target are Xg here. Trial projections and CV use the full input.
    % Within a group F is orthonormal, so cumulative sums are exact.
    % Summing individual EV across different fitted groups is not valid.
    effects(g).cum_total_pct = cumsum(effects(g).single_total_pct);
    effects(g).cum_marginal_pct = cumsum(effects(g).single_marginal_pct,1);
    effects(g).cum_effect_pct = 100*cumsum(gain(:,g))/fit.ss(g);
end
end

function P = rank_components(P,groups)
% The global ordering also indexes the rows of single_marginal_pct.
% Its columns always follow the group definitions in R.A/B.groups.
m = arrayfun(@(e) size(e.decoder,2),P.effects);
effect_id = repelem((1:numel(groups))',m);
group_rank = zeros(sum(m),1);
for g = 1:numel(groups), group_rank(effect_id==g) = (1:m(g))'; end
single_pct = vertcat(P.effects.single_total_pct);
decomp = vertcat(P.effects.single_marginal_pct);
[single_pct,order] = sort(single_pct,'descend');
P.single_marginal_pct = decomp(order,:);
effect_id = reshape(effect_id(order),[],1);
group_rank = reshape(group_rank(order),[],1);
labels = reshape({groups.label},[],1);
P.components = table((1:numel(order))',effect_id,reshape(labels(effect_id),[],1), ...
    group_rank,single_pct,'VariableNames', ...
    {'global_rank','effect_id','effect','group_rank','single_total_pct'});
for g = 1:numel(groups)
    idx = find(effect_id==g);
    if ~isempty(idx), P.effects(g).global_rank(group_rank(idx),1) = idx; end
end
end

%% Signal variance in the observed condition means
function signal = estimate_signal(Y,plan,D,cfg,P)
% This diagnostic does not alter decoder fitting, component ordering, or
% explained variance. The two estimates are stored and plotted separately.
signal = [];
if strcmp(cfg.signal_variance_method,'none'), return; end
signal = struct();
signal.methods = {};
signal.observed_group_pct = 100*P.effect_ss/P.total_ss;
signal.dof = D.dof;
signal.covariance = [];
signal.trial_difference = [];
if plan.covariance
    % Kobak et al. (2016), Variance calculations. The mean single-trial
    % covariance is on the average scale, so multiply by L exactly once.
    % All neurons share the valid trial counts in this recording. The paper
    % approximates the noise in each mean by variance / mean trial count.
    % Allocate across effects with design degrees of freedom, never CV ranks.
    theta = D.L*trace(P.noise_covariance)/mean(plan.counts);
    part = theta*(D.dof/(D.L-1));
    signal.covariance = signal_summary(P,theta,part,'Covariance');
    signal.methods{end+1} = 'covariance';
end
if ~isempty(plan.first)
    % Adapt the older trial-difference estimator to simultaneous recordings.
    % A difference cancels the mean. Its variance is twice the trial noise,
    % so dividing by sqrt(2*n_c) gives a sample on the condition-mean scale.
    % All neurons and all bins use the same two trials within a condition.
    nr = size(plan.first,2);
    draws = zeros(numel(D.cols),nr);
    divisor = reshape(sqrt(2*plan.counts),1,1,[]);
    for rep = 1:nr
        Z = (Y(:,:,plan.first(:,rep))-Y(:,:,plan.second(:,rep)))./divisor;
        Xnoise = centered(permute(Z,[1 3 2]));
        Z = contrasts(Xnoise,D);
        energy = sum(Z.^2,1);
        for g = 1:numel(D.cols)
            draws(g,rep) = sum(energy(D.cols{g}));
        end
    end
    part = mean(draws,2);
    signal.trial_difference = signal_summary(P,sum(part),part,'Trial difference');
    signal.trial_difference.theta_by_repeat = sum(draws,1);
    signal.trial_difference.group_noise_by_repeat = draws;
    signal.methods{end+1} = 'trial_difference';
end
end

function S = signal_summary(P,theta,part,label)
% A negative estimate is a diagnostic of sampling uncertainty. Keep it in
% the output. If the estimated total is nonpositive, shares are undefined.
S.label = label;
S.theta = theta;
S.total_signal_ss = P.total_ss-theta;
S.signal_fraction_pct = 100*S.total_signal_ss/P.total_ss;
S.group_noise_ss = part;
S.group_signal_ss = P.effect_ss-part;
S.group_signal_pct = nan(size(part));
if S.total_signal_ss>0
    S.group_signal_pct = 100*S.group_signal_ss/S.total_signal_ss;
    if any(S.group_signal_pct<0)
        warning('run_dPCA:NegativeGroup', ...
            '%s, %s: negative estimated group shares retained. Using signed bars.',P.name,label);
    end
else
    warning('run_dPCA:NoSignal', ...
        '%s, %s: estimated signal is nonpositive. Group percentages are undefined.',P.name,label);
end
fprintf('    %s | %s | residual SS %.5g | estimated signal %.2f%%\n', ...
    P.name,label,theta,S.signal_fraction_pct);
end

%% Projection with the fit's neuron ordering and one fixed global mean
function [means,condition,trial_id,n_used] = projection_input(src,seq,M,psth)
% condition-mean projection reuses the original fitted means when possible.
% For A projected beyond its fit window, keep fit-trial membership fixed.
% A nonfinite out-of-window bin is a gap for that trial; valid simultaneous
% trials contribute equally to their own condition's mean in that bin.
means = []; n_used = [];
if strcmp(M.points,'trial')
    condition = src.trials.condition(M.fit_trial_rows);
    trial_id = src.trials.trial_id(M.fit_trial_rows);
    return;
end
nc = height(src.conditions);
condition = (1:nc)';
trial_id = [];
if M.projection_is_window_average
    means = permute(psth,[1 3 2]);          % neuron x 1 x condition
    n_used = M.n_trials_by_condition;
elseif strcmp(M.mode,'B')
    [~,relative] = ismember(M.projection_bins,M.fit_bins);
    means = permute(psth(:,:,relative),[1 3 2]);
    n_used = repmat(M.n_trials_by_condition,1,numel(relative));
else
    bins = M.projection_bins;
    means = zeros(numel(src.unit_rows),numel(bins),nc);
    n_used = zeros(nc,numel(bins));
    for j = 1:numel(M.fit_trial_rows)
        idx = M.fit_trial_rows(j);
        c = src.trials.condition(idx);
        y = double(seq(idx).y(src.unit_rows,bins));
        good = all(isfinite(y),1);
        means(:,good,c) = means(:,good,c) + y(:,good);
        n_used(c,good) = n_used(c,good)+1;
    end
    for c = 1:nc
        good = n_used(c,:)>0;
        means(:,good,c) = means(:,good,c)./n_used(c,good);
        means(:,~good,c) = NaN;
    end
end
end

function scores = project_effect(src,seq,M,means,g,k)
% Each chosen score matrix has shape k x displayed bins x plotted points.
% Use the selected group's decoder columns and the stored fitting mean.
nt = numel(M.projection_bins);
if M.projection_is_window_average, nt = 1; end
np = numel(M.point_condition);
scores = cell(1,2);
W = cell(1,2);
for a = 1:2
    P = M.area(a);
    W{a} = P.effects(g).decoder(:,1:k(a))';
    scores{a} = zeros(k(a),nt,np);
    if k(a)>0 && strcmp(M.points,'condition_mean')
        x = reshape(means(src.area_rows{a},:,:),numel(P.mu),nt*np);
        scores{a} = reshape(W{a}*(x-P.mu),k(a),nt,np);
    end
end
if strcmp(M.points,'trial')
    % Apply the same centering and decoder to every retained trial. Nonfinite
    % display bins become gaps while the source trial IDs identify the points.
    for j = 1:np
        y = double(seq(M.fit_trial_rows(j)).y(src.unit_rows,M.projection_bins));
        if M.projection_is_window_average, y = mean(y,2); end
        y(:,~all(isfinite(y),1)) = NaN;
        for a = find(k>0)
            scores{a}(:,:,j) = W{a}*(y(src.area_rows{a},:)-M.area(a).mu);
        end
    end
end
end

%% Figure layout
function [fig,layout] = two_area_figure(caption,nrow)
% Use the same two-column layout for V1 and MT throughout all figures.
fig = figure('Name',caption,'NumberTitle','off','Color','w','Units','normalized', ...
    'Position',[0.06 0.08 0.84 0.82]);
layout = tiledlayout(fig,nrow,2,'TileSpacing','compact','Padding','compact');
title(layout,caption,'Interpreter','none');
end

%% Cross-validation and explained variance figures
function colors = group_colors(groups)
% Preserve the original palette by effect index in every figure and area.
ng = numel(groups);
hue = mod((0:ng-1)'*0.61803398875,1);
colors = hsv2rgb([hue repmat([0.65 0.78],ng,1)]);
itime = find(strcmp({groups.name},'time'),1);
if ~isempty(itime), colors(itime,:) = [0.35 0.35 0.35]; end
end

function fig = plot_cv(areas,caption)
fig = [];
if all(arrayfun(@(p) isempty(p.cv),areas)), return; end
[fig,layout] = two_area_figure([caption ' | ridge cross-validation'],1);
for a = 1:2
    ax = nexttile(layout,a);
    title(ax,areas(a).name);
    cv = areas(a).cv;
    if isempty(cv), empty_axes(ax,'No CV fit'); continue; end
    % Keep positive values on a log scale. Zero occupies one separate tick
    % on the left and is never passed to log10.
    lambda = cv.lambdas;
    x = zeros(size(lambda));
    pos = lambda>0;
    x(pos) = log10(lambda(pos));
    if any(~pos) && any(pos)
        spacing = diff(x(pos));
        if isempty(spacing), spacing = 1; end
        x(~pos) = min(x(pos))-max(0.4,median(spacing));
    end
    hold(ax,'on');
    if isscalar(x)
        plot(ax,repmat(x,size(cv.loss)),cv.loss,'.','Color',[0.72 0.78 0.84]);
    else
        plot(ax,x,cv.loss,'-','Color',[0.81 0.85 0.90],'LineWidth',0.7);
    end
    plot(ax,x,cv.mean_loss,'.-','Color',[0.12 0.32 0.60],'LineWidth',1.8,'MarkerSize',12);
    j = cv.best_index;
    plot(ax,x(j),cv.mean_loss(j),'o','MarkerFaceColor',[0.9 0.35 0.1], ...
        'MarkerEdgeColor','w','MarkerSize',9,'LineWidth',1.1);
    pick = unique([1 find(pos,1) round(linspace(1,numel(x),min(6,numel(x)))) numel(x)]);
    set(ax,'XTick',x(pick),'XTickLabel',arrayfun(@(v)sprintf('%.2g',v),lambda(pick),'UniformOutput',false));
    pad = max(0.15,(max(x)-min(x))*0.04);
    xlim(ax,[min(x)-pad max(x)+pad]);
    xlabel(ax,'Ridge lambda (positive values on log scale)');
    ylabel(ax,'Normalized CV error');
    title(ax,sprintf('%s | selected %.4g | used %.4g',areas(a).name,cv.best_lambda,areas(a).lambda_used));
    grid(ax,'on'); box(ax,'on');
end
end

function fig = plot_global(areas,groups,colors,caption,split)
% The first figure identifies each fitted group's components. The second
% splits those same components by the source of the explained variance.
if split, kind = 'contributions by source'; else, kind = 'component assignment'; end
[fig,layout] = two_area_figure([caption ' | ' kind],1);
key_ax = [];
has_net = false;
for a = 1:2
    ax = nexttile(layout,a);
    T = areas(a).components;
    title(ax,areas(a).name);
    if isempty(T), empty_axes(ax,'No estimable components'); continue; end
    hold(ax,'on');
    if split
        marked = signed_stack(ax,areas(a).single_marginal_pct,T.single_total_pct, ...
            T.global_rank,groups,colors);
        has_net = has_net || marked;
    else
        b = bar(ax,T.global_rank,T.single_total_pct,1,'FaceColor','flat','EdgeColor','none');
        b.CData = colors(T.effect_id,:);
        b.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Effect',string(T.effect));
        b.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Rank in effect',T.group_rank);
    end
    xlim(ax,[0.4 height(T)+0.6]);
    xlabel(ax,'Global component rank');
    ylabel(ax,'Explained variance (%)');
    grid(ax,'on'); box(ax,'on');
    if isempty(key_ax), key_ax = ax; end
end
group_key(key_ax,groups,colors,has_net,{});
end

function marked = signed_stack(ax,parts,net,ranks,groups,colors)
% Positive and negative contributions grow separately from zero. A black
% point marks the signed sum when a negative contribution is present.
% A dummy zero row forces MATLAB's stacked matrix behavior for k = 1.
nb = size(parts,1);
negative = any(parts < -1e-10,2);
marked = any(negative);
if nb==1
    parts(2,:) = 0;
    ranks(2,1) = NaN;
    net(2,1) = NaN;
end
x = (1:size(parts,1))';
hold(ax,'on');
for side = [1 -1]
    values = side*max(side*parts,0);
    if ~any(values(:)), continue; end
    b = bar(ax,x,values,0.90,'stacked','EdgeColor','none','BaseValue',0);
    for h = 1:numel(b)
        b(h).FaceColor = colors(h,:);
        b(h).DisplayName = groups(h).label;
        b(h).DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Source', ...
            repmat(string(groups(h).label),numel(x),1));
        b(h).DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Contribution (%)',parts(:,h));
        b(h).DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Net (%)',net);
        b(h).DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Global rank',ranks);
    end
end
if marked
    j = find(negative);
    plot(ax,j,net(j),'k.','MarkerSize',max(4,min(11,500/nb)));
end
yline(ax,0,'-','Color',[0.25 0.25 0.25],'HandleVisibility','off');
xlim(ax,[0.4 nb+0.6]);
end

function fig = plot_cumulative(areas,g,groups,colors,caption)
% All k refer to the same ordering within this fitted effect. The top row
% reconstructs the full X. The bottom row feeds only this effect to W'.
label = areas(1).effects(g).label;
[fig,layout] = two_area_figure([caption ' | ' label ' | cumulative variance'],2);
key_ax = []; has_net = false; methods = {};
for a = 1:2
    E = areas(a).effects(g);
    k = (1:numel(E.cum_total_pct))';
    for row = 1:2
        ax = nexttile(layout,2*(row-1)+a);
        title(ax,areas(a).name);
        if isempty(k), empty_axes(ax,'No estimable components'); continue; end
        hold(ax,'on');
        if row==1
            marked = signed_stack(ax,E.cum_marginal_pct,E.cum_total_pct,E.global_rank,groups,colors);
            has_net = has_net || marked;
            if isempty(key_ax), key_ax = ax; end
            % Both methods use total observed SS. The reference is a signal
            % estimate for the whole dataset, not a ceiling for these bars.
            if ~isempty(areas(a).signal)
                S = areas(a).signal;
                methods = S.methods;
                for j = 1:numel(methods)
                    estimate = S.(methods{j});
                    [style,color] = signal_style(methods{j});
                    yline(ax,estimate.signal_fraction_pct,style,'Color',color,'LineWidth',1.4);
                end
            end
            ylabel(ax,{'Cumulative total','explained variance (%)'});
        else
            b = bar(ax,k,E.cum_effect_pct,0.88,'FaceColor',colors(g,:),'EdgeColor','none');
            b.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Global rank of added dPC',E.global_rank);
            ylabel(ax,{'Cumulative explained variance','within marginalization (%)'});
        end
        xlim(ax,[0.4 k(end)+0.6]);
        xlabel(ax,'k (first k dPCs of this effect)');
        grid(ax,'on'); box(ax,'on');
    end
end
group_key(key_ax,groups,colors,has_net,methods);
end

function [style,color,label] = signal_style(method)
if strcmp(method,'covariance')
    style = '--'; color = [0.1 0.1 0.1]; label = 'Signal (covariance)';
else
    style = ':'; color = [0.63 0.13 0.46]; label = 'Signal (trial difference)';
end
end

function group_key(ax,groups,colors,has_net,methods)
if isempty(ax), return; end
hold(ax,'on');
names = strrep({groups.name},'_x_',' x ');
handles = gobjects(1,numel(groups));
for g = 1:numel(groups)
    handles(g) = plot(ax,NaN,NaN,'s','Color',colors(g,:),'MarkerFaceColor',colors(g,:));
end
if has_net
    handles(end+1) = plot(ax,NaN,NaN,'k.','MarkerSize',12);
    names{end+1} = 'Net explained variance';
end
for j = 1:numel(methods)
    [style,color,label] = signal_style(methods{j});
    handles(end+1) = plot(ax,NaN,NaN,style,'Color',color,'LineWidth',1.5);
    names{end+1} = label;
end
lg = legend(ax,handles,names,'Interpreter','none','NumColumns',min(5,numel(handles)));
lg.Layout.Tile = 'south';
end

function fig = plot_signal(areas,groups,colors,caption)
% Show observed composition and a separate panel for each requested noise
% estimate. Only nonnegative compositions are valid pie charts. Signed
% estimates use bars, preserving negative values without renormalization.
fig = [];
first = find(arrayfun(@(p) ~isempty(p.signal),areas),1);
if isempty(first), return; end
methods = areas(first).signal.methods;
nrow = 1+numel(methods);
[fig,layout] = two_area_figure([caption ' | variance by marginalization'],nrow);
key_ax = [];
for a = 1:2
    S = areas(a).signal;
    for row = 1:nrow
        ax = nexttile(layout,2*(row-1)+a);
        if isempty(S), empty_axes(ax,'No estimable mean variance'); continue; end
        if row==1
            shares = S.observed_group_pct;
            label = [areas(a).name ' | observed means'];
        else
            estimate = S.(methods{row-1});
            shares = estimate.group_signal_pct;
            label = sprintf('%s | %s | signal %.2f%% of observed', ...
                areas(a).name,estimate.label,estimate.signal_fraction_pct);
        end
        if any(~isfinite(shares))
            empty_axes(ax,'Group shares undefined for nonpositive signal');
        elseif any(shares<0)
            b = bar(ax,1:numel(shares),shares,0.85,'FaceColor','flat','EdgeColor','none');
            b.CData = colors;
            b.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Effect',string({groups.label})');
            xlim(ax,[0.4 numel(shares)+0.6]);
            xlabel(ax,'Marginalization index'); ylabel(ax,'Signal share (%)');
            grid(ax,'on'); box(ax,'on');
        else
            % Omit exact zero slices only. Keep all values in P.signal.
            ids = find(shares>0);
            if numel(ids)==1
                % A scalar passed to pie can be treated as a fraction.
                angle = linspace(0,2*pi,201);
                patch(ax,cos(angle),sin(angle),colors(ids,:),'EdgeColor','w');
                text(ax,0,0,'100%','HorizontalAlignment','center','Color','w');
                axis(ax,'equal'); axis(ax,'off');
            elseif ~isempty(ids)
                h = pie(ax,shares(ids));
                for j = 1:numel(ids)
                    g = ids(j);
                    set(h(2*j-1),'FaceColor',colors(g,:),'EdgeColor','w', ...
                        'DisplayName',sprintf('%s  %.3g%%',groups(g).label,shares(g)));
                    if shares(g)>=4
                        set(h(2*j),'String',sprintf('%.1f%%',shares(g)));
                    else
                        set(h(2*j),'String','');
                    end
                end
            end
        end
        title(ax,label,'Interpreter','none');
        if isempty(key_ax), key_ax = ax; end
    end
end
group_key(key_ax,groups,colors,false,{});
end

function choice = ask_other_effect(mode,groups,remaining)
% The fitted group labels reflect the current mode and time grouping.
fprintf('\nMode %s | Other effects\n',mode);
for j = 1:numel(remaining)
    fprintf('  %2d  %s\n',j,groups(remaining(j)).label);
end
prompt = sprintf('Select another effect (1-%d) [Return/0 = finish mode %s]: ', ...
    numel(remaining),mode);
choice = ask_choice(prompt,numel(remaining));
end

function k = ask_dimensions(mode,area,label,available)
% Accept an integer component count for one area and effect. Return and 0
% both select zero components, allowing that area's projection to be skipped.
k = 0;
if available==0
    fprintf('%s | %s | %s: no estimable axes.\n',mode,area,label);
    return;
end
prompt = sprintf('%s | %s | %s: select first k of %d [Return/0 = skip]: ', ...
    mode,area,label,available);
k = ask_choice(prompt,available);
end

function choice = ask_choice(prompt,limit)
% Read a single number as text. A blank response has the same effect as 0.
choice = 0;
while true
    answer = strtrim(input(prompt,'s'));
    if isempty(answer), return; end
    value = str2double(answer);
    if isreal(value) && isfinite(value) && value==fix(value) && value>=0 && value<=limit
        choice = value;
        return;
    end
    fprintf('Enter one integer from 0 to %d.\n',limit);
end
end

function empty_axes(ax,message)
% Display a status message when an area has no fitted or selected components.
axis(ax,'off');
text(ax,0.5,0.5,message,'Units','normalized','HorizontalAlignment','center','Color',[0.35 0.35 0.35]);
end

%% Decoder coordinates of individual trials or full conditions
function fig = plot_projection(src,M,spec,scores,k,n_arrows,caption)
% Display up to three decoder coordinates per panel. Each observation is a
% complete condition or a trial, colored by the selected stimulus factors.
times = M.projection_time_ms;
if isempty(times)
    time_text = 'window means';
elseif numel(times)==1
    time_text = sprintf('bin %g ms',times);
else
    time_text = sprintf('trajectory %g to %g ms',times(1),times(end));
end
nrow = ceil(max(k)/3);
caption = sprintf('%s | %s | %s | %s',caption,spec.label,M.points,time_text);
[fig,layout] = two_area_figure(caption,nrow);
[palette,index,levels,color_label] = projection_colors(src,M.point_condition,spec);
colormap(fig,palette);
show_time = numel(times)>1;
color_ax = [];
for row = 1:nrow
    for a = 1:2
        ax = nexttile(layout,(row-1)*2+a);
        % Continue through the chosen components in consecutive groups of three.
        dims = 3*(row-1)+1:min(3*row,k(a));
        title(ax,src.area_names{a});
        if isempty(dims)
            empty_axes(ax,sprintf('%d dPCs selected',k(a)));
            continue;
        end
        hold(ax,'on');
        for level = 1:size(palette,1)
            obs = find(index==level);
            if isempty(obs), continue; end
            nt = size(scores{a},2);
            % Columns are separate observations, rows are successive times.
            coord = cell(1,numel(dims));
            for d = 1:numel(dims)
                coord{d} = reshape(scores{a}(dims(d),:,obs),nt,[]);
            end
            if show_time
                % A single retained component is shown against time. With two
                % or three components, time follows the path through scores.
                if numel(dims)==1
                    coord = {repmat(times(:),1,numel(obs)),coord{1}};
                end
                draw_paths(ax,coord,palette(level,:),n_arrows);
            else
                if numel(dims)==1, coord{2} = zeros(size(coord{1})); end
                if numel(coord)==3
                    scatter3(ax,coord{:},12,palette(level,:),'filled','MarkerFaceAlpha',0.65);
                else
                    scatter(ax,coord{:},12,palette(level,:),'filled','MarkerFaceAlpha',0.65);
                end
            end
        end
        names = arrayfun(@(d) sprintf('dPC %d',d),dims,'UniformOutput',false);
        if numel(dims)==1 && show_time
            xlabel(ax,'Time from stimulus onset (ms)'); ylabel(ax,names{1});
        else
            xlabel(ax,names{1});
            if numel(dims)==1
                ax.YTick = []; ylim(ax,[-1 1]);
            else
                ylabel(ax,names{2}); axis(ax,'equal');
            end
            if numel(dims)==3
                zlabel(ax,names{3}); view(ax,35,24); axis(ax,'vis3d');
            end
        end
        grid(ax,'on'); box(ax,'on');
        caxis(ax,[0.5 size(palette,1)+0.5]);
        color_ax = ax;
    end
end
if ~isempty(levels)
    cb = colorbar(color_ax);
    cb.Layout.Tile = 'east';
    % Label a subset of large interaction grids while plotting every point.
    ticks = 1:size(levels,1);
    if size(levels,2)>1 && numel(ticks)>12
        ticks = round(linspace(1,numel(ticks),12));
    end
    labels = cell(size(ticks));
    for j = 1:numel(ticks)
        parts = arrayfun(@(x) sprintf('%g',x),levels(ticks(j),:),'UniformOutput',false);
        labels{j} = strjoin(parts,' / ');
    end
    cb.Ticks = ticks;
    cb.TickLabels = labels;
    cb.Label.String = color_label;
end
end

function [palette,index,levels,label] = projection_colors(src,condition,spec)
% Time determines bin order along each trajectory. Only stimulus factors
% determine its color, including in separate and merged time interactions.
factors = src.factor_names(spec.contrast(1:numel(src.factor_names)));
if isempty(factors)
    % Pure time has no stimulus contrast.
    palette = [0.38 0.38 0.38];
    index = ones(size(condition)); levels = []; label = '';
    return;
elseif numel(factors)>1
    % A combination gets the same color across trials, bins and areas.
    % Build the key on the full condition grid before indexing observations.
    [levels,~,by_condition] = unique(src.conditions{:,factors},'rows');
    index = by_condition(condition);
    n = size(levels,1);
    hue = mod((0:n-1)'*0.61803398875,1);
    palette = hsv2rgb([hue repmat([0.8 0.85],n,1)]);
    label = strjoin(factors,' / ');
    return;
end
% A single stimulus factor keeps its original physical color scale.
name = factors{1};
j = find(strcmp(src.factor_names,name),1);
levels = src.levels{j}(:);
values = src.conditions.(name);
[~,index] = ismember(values(condition),levels);
switch name
    case 'ori',   period = 180; label = 'Orientation (deg)';
    case 'dir',   period = 360; label = 'Direction (deg)';
    case 'sf',    period = 0;   label = 'SF (cycles/deg)';
    case 'speed', period = 0;   label = 'Speed (deg/s)';
end
% Identical mapping to run_staticPCA: physical angle controls hue, while
% sorted SF and speed levels index parula in both areas and modes.
if period>0
    palette = hsv2rgb([mod(levels,period)/period repmat([0.8 0.85],numel(levels),1)]);
else
    palette = parula(numel(levels));
end
end

function draw_paths(ax,coord,color,n_arrows)
% One graphics object per level, with a NaN separator after every trial or
% full condition. Nonfinite bins also split the line within that observation.
[nt,np] = size(coord{1});
line_coords = cell(size(coord));
for d = 1:numel(coord)
    padded = [coord{d};nan(1,np)];
    line_coords{d} = padded(:);
end
style = {'Color',color,'LineWidth',0.65,'Marker','.','MarkerSize',3};
if numel(coord)==3
    plot3(ax,line_coords{:},style{:});
else
    plot(ax,line_coords{:},style{:});
end
na = min(n_arrows,nt-1);
if na==0, return; end
% Choose actual moving, finite time steps for each trajectory. A flat or
% missing middle bin should not hide the time direction of a moving trace.
finite_step = true(nt-1,np);
moving = false(nt-1,np);
for d = 1:numel(coord)
    first = coord{d}(1:end-1,:); last = coord{d}(2:end,:);
    finite_step = finite_step & isfinite(first) & isfinite(last);
    moving = moving | (first~=last);
end
steps = zeros(na*np,1);
count = 0;
for j = 1:np
    good = find(finite_step(:,j) & moving(:,j));
    take = min(na,numel(good));
    if take==0, continue; end
    ord = round((1:take)*(numel(good)+1)/(take+1));
    steps(count+(1:take)) = (j-1)*nt + good(ord);
    count = count+take;
end
if count==0, return; end
steps = steps(1:count);
starts = cell(size(coord)); delta = cell(size(coord));
for d = 1:numel(coord)
    first = coord{d}(steps);
    movement = coord{d}(steps+1)-first;
    starts{d} = first(:); delta{d} = movement(:);
end
% The scale argument 0 draws each arrow along its actual time step.
style = {'Color',color,'LineWidth',0.9,'MaxHeadSize',0.75};
if numel(coord)==3
    quiver3(ax,starts{:},delta{:},0,style{:});
else
    quiver(ax,starts{:},delta{:},0,style{:});
end
end
