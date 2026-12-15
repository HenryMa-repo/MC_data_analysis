%% run_staticPCA
% Static, single-session PCA of Motion Cloud responses in V1 and MT.
% Edit the User settings section, then run the script. Results are stored
% in the workspace variable R. Each trial supplies one observation per area.
%
%   R.trials and R.conditions label the rows of trial_score and
%   condition_score, respectively.
%   R.area(a).trial_averaged and .all_trials each contain coeff, mu,
%   latent, explained (% of the fit variance), trial_score, condition_score
%   and n_fit. Coefficient rows follow R.area(a).unit_rows in the selected
%   response's trial.y. R.figures contains the figure handles for both fits.

%% User settings
session_id = 'RafiL001p0094_g1';
catgt_folder = fullfile('I:\MC_np_data', session_id, ['catgt_' session_id]);
% The two data_runs_trialshuffled_*.mat files have the same layout.
data_file = fullfile(catgt_folder, 'data_runs.mat');
stim_tag = '[MC_200_3_200isi_frame_hsp]';
time_window_ms = [100 220];     % Bin centers in [start, stop) ms from stimulus onset

plot_custom_3d = false;         % Ask for the custom figures' point type and whether to save
overview_points = 'condition_mean';     % 'trial' or 'condition_mean' for the four overview scatter plots
custom_pcs = [1 2 3];           % X, Y and Z axes when plot_custom_3d is true
custom_label = 'dir';           % ori | dir | sf | speed

data_content = 'raw_sqrt_smoothfr';
% data_content options written by processing_to_count_and_fr.m:
%   Original count/rate:                    raw_count, raw_fr
%   Square root or temporal smoothing:      raw_count_sqrt, raw_smoothfr, raw_sqrt_smoothfr
%   Z-score of counts:                      z_within_trial, z_within_condition, z_across_conditions
%   Z-score of square-root smoothed FR:     z_sqrt_smoothfr_within_trial,
%                                           z_sqrt_smoothfr_within_condition, z_sqrt_smoothfr_across_conditions
%   Subtract each trial's time mean:        demean_count_within_trial, demean_fr_within_trial,
%                                           demean_sqrt_smoothfr_within_trial
%   Subtract each condition's PSTH:         demean_count_within_t_and_condition,
%                                           demean_fr_within_t_and_condition, demean_sqrt_smoothfr_within_t_and_condition
%   Subtract the all-trial PSTH per bin:    demean_count_within_t_across_condition,
%                                           demean_fr_within_t_across_condition, demean_sqrt_smoothfr_within_t_across_condition
%   Demean each trial, divide by the pooled SD in its condition: demean_pooledsd_within_condition
% An individual run lists its available options in data_runs{r}.data_fields.

%% Read the selected response and collapse the time axis
factor_names = {'ori','dir','sf','speed'};
area_names = {'V1','MT'};
data_content = char(data_content);
stim_tag = char(stim_tag);
data_file = char(data_file);
validateattributes(plot_custom_3d, {'logical','numeric'}, {'scalar','binary'});
point_modes = {'trial','condition_mean'};
overview_mode = find(strcmpi(overview_points, point_modes));
if numel(overview_mode) ~= 1
    error('overview_points must be ''trial'' or ''condition_mean''.');
end
if plot_custom_3d
    sel_factor = find(strcmpi(custom_label, factor_names));
    if numel(sel_factor) ~= 1, error('custom_label must be ori, dir, sf, or speed.'); end
    validateattributes(custom_pcs, {'numeric'}, {'vector','numel',3,'real','finite','integer','positive'});
    custom_pcs = double(custom_pcs(:)');
    if numel(unique(custom_pcs)) ~= 3, error('Select three different PCs.'); end
end
validateattributes(time_window_ms, {'numeric'}, {'vector','numel',2,'real','finite','increasing'});
time_window_ms = double(time_window_ms(:)');
if ~isfile(data_file), error('Cannot find %s. Set data_file to a prepared data_runs MAT file.', data_file); end
S = load(data_file, 'data_runs');
if ~isfield(S, 'data_runs') || ~iscell(S.data_runs), error('Expected cell array data_runs in %s.', data_file); end
tags = cellfun(@(r) r.stim_tag, S.data_runs, 'UniformOutput', false);
match = find(strcmp(stim_tag, tags));
if numel(match) ~= 1
    error('Expected one run matching %s. Available tags: %s', stim_tag, strjoin(tags, ', '));
end
run = S.data_runs{match};
clear S;
if ~any(strcmp(data_content, run.data_fields)) || ~isfield(run, data_content)
    error('Unknown data_content "%s" for %s. Available: %s', data_content, stim_tag, strjoin(run.data_fields, ', '));
end
bin_ms = 1000 * double(run.bin_centers(:));
edges_ms = 1000 * double(run.bin_edges(:));
% Half-open interval using bin centers; tolerate rounding from seconds to ms.
tol_ms = 32 * eps(max([1; abs(edges_ms)]));
if time_window_ms(1) < edges_ms(1)-tol_ms || time_window_ms(2) > edges_ms(end)+tol_ms
    error('Window must lie within the recorded interval [%g, %g] ms.', edges_ms(1), edges_ms(end));
end
use_bins = find(bin_ms >= time_window_ms(1)-tol_ms & bin_ms < time_window_ms(2)-tol_ms);
if isempty(use_bins), error('No bin centers fall in [%g, %g) ms.', time_window_ms); end

seq = run.(data_content);
if isempty(seq), error('No retained trials for %s.', data_content); end
group_sizes = response_group_sizes(run, data_content);
unit_area = repelem(reshape(run.group_name, 1, []), group_sizes);
used_rows = find(strcmpi(unit_area, area_names{1}) | strcmpi(unit_area, area_names{2}));
if isempty(used_rows), error('No V1 or MT neurons in the selected response.'); end
trial_id = reshape([seq.trialId], [], 1);
validateattributes(trial_id, {'numeric'}, {'finite','integer','positive','<=',numel(run.condition_index_per_trial_full)});
if numel(trial_id) ~= numel(seq) || numel(unique(trial_id)) ~= numel(seq), error('Invalid or duplicate trialId.'); end
source_condition = reshape(run.condition_index_per_trial_full(trial_id), [], 1);
cond_defs = run.conditions_full;
clear run;

% Use the upstream response as stored (including zeros from NaN strategy 4).
% With retained NaNs, keep a common complete set of trials for both areas
% and both fits. Only V1/MT entries inside this window affect this check.
X = zeros(numel(seq), numel(used_rows));
unit_scale = zeros(numel(used_rows), 1);
valid_trial = true(numel(seq), 1);
for t = 1:numel(seq)
    if ~isequal(size(seq(t).y), [numel(unit_area), numel(bin_ms)])
        error('Trial %d: y does not match the response-specific unit counts and bin centers.', trial_id(t));
    end
    window = double(seq(t).y(used_rows, use_bins));
    valid_trial(t) = all(isfinite(window(:)));
    if valid_trial(t)
        X(t,:) = mean(window, 2)';
        unit_scale = max(unit_scale, max(abs(window), [], 2));
    end
end
clear seq window;
R = struct();
R.excluded_trial_ids = trial_id(~valid_trial);
if ~any(valid_trial), error('All trials have a nonfinite V1/MT value in the selected window.'); end
if ~all(valid_trial)
    warning('run_staticPCA:NonfiniteTrials', 'Omitted %d trials with nonfinite window data. See R.excluded_trial_ids.', nnz(~valid_trial));
end
trial_id = trial_id(valid_trial);
source_condition = source_condition(valid_trial);
X = X(valid_trial,:);
validateattributes(source_condition, {'numeric'}, {'finite','integer','positive','<=',numel(cond_defs)});

% Group by the four physical stimulus parameters, even if an upstream run
% has multiple source condition IDs for one physical combination.
if ~all(isfield(cond_defs, factor_names))
    error('Run %s needs ori, dir, sf and speed in conditions_full.', stim_tag);
end
labels = zeros(numel(trial_id), numel(factor_names));
for j = 1:numel(factor_names)
    f = factor_names{j};
    values = arrayfun(@(c) double(c.(f)), cond_defs(source_condition));
    if ~isreal(values) || any(~isfinite(values(:))), error('Invalid %s label in the selected trials.', f); end
    labels(:,j) = values(:);
end
[levels, ~, condition] = unique(labels, 'rows');
n_per_condition = accumarray(condition, 1);
% Each row of mean_weights averages all retained trials of one condition.
mean_weights = sparse(condition, (1:numel(condition))', 1 ./ n_per_condition(condition), ...
    size(levels,1), numel(condition));

R.data_file = data_file;
R.stim_tag = stim_tag;
R.data_content = data_content;
R.time_window_ms = time_window_ms;
R.bin_indices = use_bins;
R.bin_centers_ms = bin_ms(use_bins);
R.trials = [table(trial_id, source_condition, condition), array2table(labels, 'VariableNames', factor_names)];
R.conditions = array2table(levels, 'VariableNames', factor_names);
R.conditions.n_trials = n_per_condition;
R.overview_points = point_modes{overview_mode};
R.plot_custom_3d = logical(plot_custom_3d);
fprintf('%s | %s | [%g, %g) ms | %d bins, %d trials, %d conditions\n', ...
    stim_tag, data_content, time_window_ms(1), time_window_ms(2), numel(use_bins), size(X,1), size(levels,1));

%% Fit independently in V1 and MT
for a = 1:numel(area_names)
    mask = strcmpi(unit_area(used_rows), area_names{a});
    trial_x = X(:,mask);
    cond_x = mean_weights * trial_x;
    scale = max([0; unit_scale(mask)]);
    R.area(a).name = area_names{a};
    R.area(a).unit_rows = reshape(used_rows(mask), [], 1);
    R.area(a).trial_averaged = fit_pca(cond_x, trial_x, cond_x, scale);
    R.area(a).all_trials = fit_pca(trial_x, trial_x, cond_x, scale);
    fprintf('  %s: %d neurons; %d condition-mean PCs, %d all-trial PCs.\n', ...
        area_names{a}, nnz(mask), numel(R.area(a).trial_averaged.latent), numel(R.area(a).all_trials.latent));
end

%% One variance figure and four overviews per fit
methods = {'trial_averaged','all_trials'};
method_names = {'Trial-averaged PCA','All-trial PCA'};
score_fields = {'trial_score','condition_score'};
point_labels = {labels, levels};
point_titles = {'Single trials','Condition means'};
overview_pcs = reshape(1:12, 3, 4)';
captions = cell(size(methods));
for m = 1:numel(methods)
    key = methods{m};
    captions{m} = sprintf('%s | %s | %g-%g ms', method_names{m}, data_content, time_window_ms(1), time_window_ms(2));
    F = struct();
    F.variance = plot_variance(R.area, key, captions{m});
    caption = [captions{m} ' | ' point_titles{overview_mode}];
    for j = 1:numel(factor_names)
        F.overview.(factor_names{j}) = plot_scores(R.area, key, score_fields{overview_mode}, ...
            caption, overview_pcs, factor_names{j}, point_labels{overview_mode}(:,j));
    end
    R.figures.(key) = F;
end

%% Optional custom view and save prompts
if plot_custom_3d
    drawnow;
    show_condition_means = ask_yes_no( ...
        'Plot condition means in both custom figures? (n = single trials)', overview_mode == 2);
    custom_mode = 1 + double(show_condition_means);
    R.custom_points = point_modes{custom_mode};
    R.custom_pcs = custom_pcs;
    R.custom_label = factor_names{sel_factor};
    [~, source_name] = fileparts(data_file);
    for m = 1:numel(methods)
        key = methods{m};
        caption = [captions{m} ' | ' point_titles{custom_mode}];
        R.figures.(key).custom = plot_scores(R.area, key, score_fields{custom_mode}, ...
            caption, custom_pcs, R.custom_label, point_labels{custom_mode}(:,sel_factor));
    end
    for m = 1:numel(methods)
        key = methods{m};
        stem = sprintf('staticPCA_%s_%s_%s_%g-%gms_PC%d-%d-%d_%s_%s', source_name, key, data_content, ...
            time_window_ms(1), time_window_ms(2), custom_pcs(1), custom_pcs(2), custom_pcs(3), R.custom_label, R.custom_points);
        R.saved_files.(key) = save_custom_view(R.figures.(key).custom, method_names{m}, fileparts(data_file), stem);
    end
end

%% Local functions
function counts = response_group_sizes(run, field)
% Strategy 6 stores a separate groupd for each response. The preparer uses
% response_details when a derived field name would exceed namelengthmax.
flat = [field '_groupd'];
if isfield(run, flat)
    counts = run.(flat);
elseif isfield(run, 'response_details') && isfield(run.response_details, field) && ...
        isfield(run.response_details.(field), 'groupd')
    counts = run.response_details.(field).groupd;
elseif isfield(run, 'groupd')
    counts = run.groupd;
else
    error('Missing groupd for response %s.', field);
end
validateattributes(counts, {'numeric'}, {'vector','finite','integer','nonnegative','numel',numel(run.group_name)});
counts = reshape(double(counts), 1, []);
end

function P = fit_pca(fit_x, trial_x, cond_x, bin_scale)
% Standard centered PCA via SVD. Rows are observations and columns neurons.
% Both projections use the fit's own grand mean, with equal weight per fit row.
[n, d] = size(fit_x);
P.mu = mean(fit_x, 1);
P.n_fit = n;
P.coeff = zeros(d,0);
P.latent = zeros(0,1);
P.explained = zeros(0,1);
if n >= 2 && d > 0
    centered = fit_x - P.mu;
    [~, S, V] = svd(centered, 'econ');
    s = diag(S);
    % For a residual field, averaging across time or across trials can leave
    % only rounding error. Use the in-window signal scale to recognize it.
    tol = max(max(n,d)*eps(s(1)), 8*sqrt(double(n)*d)*eps(bin_scale));
    k = min([nnz(s > tol), n-1, d]);
    if k > 0
        P.coeff = V(:,1:k);
        % Choose a reproducible sign: largest absolute loading is positive.
        for j = 1:k
            [~, peak] = max(abs(P.coeff(:,j)));
            if P.coeff(peak,j) < 0, P.coeff(:,j) = -P.coeff(:,j); end
        end
        P.latent = s(1:k).^2 / (n-1);
        rel = (s / s(1)).^2;
        P.explained = 100 * rel(1:k) / sum(rel);
    end
end
P.trial_score = (trial_x - P.mu) * P.coeff;
% For the all-trial fit this equals averaging the projected trials within
% each condition because the projection uses one common mu and coeff.
P.condition_score = (cond_x - P.mu) * P.coeff;
end

function fig = plot_variance(areas, key, caption)
fig = figure('Name', [caption ' | explained variance'], 'NumberTitle','off', 'Color','w');
ax = axes('Parent', fig);
hold(ax,'on');
for a = 1:numel(areas)
    pct = areas(a).(key).explained;
    if isempty(pct)
        plot(ax, NaN, NaN, '-', 'DisplayName',[areas(a).name ' (no estimable PCs)']);
    else
        plot(ax, 1:numel(pct), pct, '.-', 'LineWidth',1.6, 'MarkerSize',10, 'DisplayName',areas(a).name);
    end
end
xlabel(ax,'PC number'); ylabel(ax,'Variance explained per PC (%)');
title(ax, caption, 'Interpreter','none'); legend(ax,'Location','northeast');
grid(ax,'on'); box(ax,'off');
end

function fig = plot_scores(areas, key, score_field, caption, pc_rows, factor, point_values)
% All four colorings share the scores and the view. One indexed color per
% factor level gives the same color to a value in both areas and both fits.
[values, ~, color_index] = unique(point_values);
switch factor
    case 'ori'
        period = 180; factor_title = 'Orientation (deg)';
    case 'dir'
        period = 360; factor_title = 'Direction (deg)';
    case 'sf'
        period = 0; factor_title = 'SF (cycles/deg)';
    case 'speed'
        period = 0; factor_title = 'Speed (deg/s)';
end
if period > 0
    hues = mod(values(:), period) / period;
    palette = hsv2rgb([hues, repmat([0.8 0.85], numel(values), 1)]);
else
    palette = parula(numel(values));
end
nrow = size(pc_rows,1);
if nrow == 1
    caption = sprintf('%s | PC%d, PC%d, PC%d', caption, pc_rows(1), pc_rows(2), pc_rows(3));
    position = [0.12 0.18 0.75 0.58];
else
    position = [0.08 0.06 0.77 0.85];
end
caption = [caption ' | ' factor];
fig = figure('Name',caption, 'NumberTitle','off', 'Color','w', 'Units','normalized', 'Position',position);
layout = tiledlayout(fig, nrow, numel(areas), 'TileSpacing','compact', 'Padding','compact');
title(layout, caption, 'Interpreter','none');
colormap(fig, palette);
color_ax = [];
for r = 1:nrow
    pcs = pc_rows(r,:);
    for a = 1:numel(areas)
        ax = nexttile(layout);
        sc = areas(a).(key).(score_field);
        if size(sc,2) < max(pcs)
            axis(ax,'off');
            text(ax, 0.5, 0.5, sprintf('%s: PC%d, %d, %d\n%d estimable PCs', ...
                areas(a).name, pcs(1), pcs(2), pcs(3), size(sc,2)), ...
                'Units','normalized', 'HorizontalAlignment','center', 'Color',[0.35 0.35 0.35]);
            continue;
        end
        scatter3(ax, sc(:,pcs(1)), sc(:,pcs(2)), sc(:,pcs(3)), 12, color_index, ...
            'filled', 'MarkerEdgeColor','none', 'MarkerFaceAlpha',0.65);
        caxis(ax,[0.5 numel(values)+0.5]);
        xlabel(ax,sprintf('PC%d',pcs(1))); ylabel(ax,sprintf('PC%d',pcs(2))); zlabel(ax,sprintf('PC%d',pcs(3)));
        if r == 1, title(ax, areas(a).name); end
        view(ax, 35, 24); axis(ax,'equal'); axis(ax,'vis3d'); grid(ax,'on'); box(ax,'on');
        color_ax = ax;
    end
end
if ~isempty(color_ax)
    cb = colorbar(color_ax);
    cb.Layout.Tile = 'east';
    cb.Ticks = 1:numel(values);
    cb.TickLabels = arrayfun(@(v) sprintf('%g',v), values, 'UniformOutput',false);
    cb.Label.String = factor_title;
end
rotate3d(fig,'on');
end

function files = save_custom_view(fig, method, folder, default_stem)
files = {};
if ~isgraphics(fig,'figure'), return; end
figure(fig);
drawnow;
fprintf('\n%s custom figure: rotate the two panels to the desired view, then answer here.\n', method);
if ~ask_yes_no('Save this custom figure?', false) || ~isgraphics(fig,'figure'), return; end
if isempty(folder), folder = pwd; end
fprintf('Output folder: %s\n', folder);
while true
    name = strtrim(input(sprintf('File name [%s]: ',default_stem),'s'));
    if isempty(name), name = default_stem; end
    [parent, base, ext] = fileparts(name);
    if ~any(strcmpi(ext,{'.fig','.png'})), base = [base ext]; end
    if isempty(base)
        fprintf('Enter a base name for the figure.\n'); continue;
    end
    if isempty(regexp(parent, '^([A-Za-z]:[\\/]|[\\/])', 'once'))
        parent = fullfile(folder, parent);
    end
    if isfolder(parent), break; end
    fprintf('Folder does not exist: %s\n', parent);
end
stem = fullfile(parent, base);
formats = {'.fig','.png'};
save_fig = ask_yes_no('Save MATLAB .fig?',true);
save_png = ask_yes_no('Save PNG?',true);
requested = [save_fig, save_png];
for j = 1:numel(formats)
    if ~requested(j), continue; end
    file = [stem formats{j}];
    if isfile(file) && ~ask_yes_no(sprintf('Overwrite %s?',file),false), continue; end
    if ~isgraphics(fig,'figure'), break; end
    try
        if j == 1
            savefig(fig, file);
        else
            set(fig, 'PaperPositionMode','auto');
            print(fig, file, '-dpng', '-r300');
        end
        files{end+1} = file; %#ok<AGROW>
        fprintf('Saved %s\n', file);
    catch err
        warning('run_staticPCA:SaveFailed', 'Could not save %s: %s', file, err.message);
    end
end
end

function answer = ask_yes_no(prompt, default_yes)
if default_yes, hint = 'Y/n'; else, hint = 'y/N'; end
while true
    reply = lower(strtrim(input(sprintf('%s [%s]: ', prompt, hint), 's')));
    if isempty(reply), answer = default_yes; return; end
    if any(strcmp(reply,{'y','yes'})), answer = true; return; end
    if any(strcmp(reply,{'n','no'})), answer = false; return; end
    fprintf('Enter y or n, or press Enter for the default.\n');
end
end
