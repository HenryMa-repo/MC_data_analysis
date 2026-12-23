%% run_preferred_speed_by_sf
% Preferred tested speed at each of the three Motion Cloud SFs, by neuron.
% Edit the settings below and run this script. R.sf_levels and R.speed_levels
% label dimensions 2 and 3 of R.area(a).mean_response (neuron x SF x speed).
% Columns of preferred_speed follow R.sf_levels. Rows follow unit_rows in
% the selected response's trial.y. peak_mask records all maximizing speeds.
% A missing or tied preference is NaN. Only complete speed triplets are
% plotted, with overlapping coordinates grouped in each view.

%% User settings
session_id = 'RafiL001p0094_g1';
catgt_folder = fullfile('I:\MC_np_data', session_id, ['catgt_' session_id]);
data_file = fullfile(catgt_folder, 'data_runs.mat');
stim_tag = '[MC_200_3_200isi_frame_hsp]';
time_window_ms = [0 250];       % Bin centers in [start, stop) from stimulus onset
data_content = 'raw_sqrt_smoothfr';
% Same response fields as in run_staticPCA, e.g. raw_fr or raw_smoothfr.
% The selected run lists its available fields in data_runs{r}.data_fields.
speed_axis_scale = 'log';         % 'log' or 'linear'; ticks show actual speeds (deg/s)
area_names = {'V1','MT'};
area_colors = [0.0000 0.4470 0.7410; 0.8500 0.3250 0.0980];

%% Read the selected run and time window
validateattributes(time_window_ms, {'numeric'}, {'vector','numel',2,'real','finite','increasing'});
time_window_ms = double(time_window_ms(:)');
speed_axis_scale = validatestring(speed_axis_scale, {'log','linear'});
data_file = char(data_file);
stim_tag = char(stim_tag);
data_content = char(data_content);
if ~isfile(data_file), error('Cannot find prepared data file %s.', data_file); end
S = load(data_file, 'data_runs');
if ~isfield(S, 'data_runs') || ~iscell(S.data_runs), error('Expected cell array data_runs in %s.', data_file); end
tags = cellfun(@(r) r.stim_tag, S.data_runs, 'UniformOutput', false);
match = find(strcmp(stim_tag, tags));
if numel(match) ~= 1
    error('Expected one run matching %s. Available tags: %s', stim_tag, strjoin(tags, ', '));
end
selected_run = S.data_runs{match};
clear S;
if ~any(strcmp(data_content, selected_run.data_fields)) || ~isfield(selected_run, data_content)
    error('Unknown data_content "%s". Available: %s', data_content, strjoin(selected_run.data_fields, ', '));
end
bin_ms = 1000 * double(selected_run.bin_centers(:));
edges_ms = 1000 * double(selected_run.bin_edges(:));
tol_ms = 32 * eps(max([1; abs(edges_ms)]));
if time_window_ms(1) < edges_ms(1)-tol_ms || time_window_ms(2) > edges_ms(end)+tol_ms
    error('Window must lie within the recorded interval [%g, %g] ms.', edges_ms(1), edges_ms(end));
end
use_bins = find(bin_ms >= time_window_ms(1)-tol_ms & bin_ms < time_window_ms(2)-tol_ms);
if isempty(use_bins), error('No bin centers fall in [%g, %g) ms.', time_window_ms); end

%% Identify physical conditions and align neuron rows
factor_names = {'sf','speed','ori','dir'};
defs = selected_run.conditions_full;
if isempty(defs) || ~all(isfield(defs, factor_names))
    error('Run %s needs sf, speed, ori and dir in conditions_full.', stim_tag);
end
labels = zeros(numel(defs), numel(factor_names));
for k = 1:numel(factor_names)
    field = factor_names{k};
    values = arrayfun(@(c) c.(field), defs);
    validateattributes(values, {'numeric'}, {'real','finite','numel',numel(defs)}, '', field);
    labels(:,k) = values(:);
end
[conditions, ~, physical_condition] = unique(labels, 'rows');
[sf_levels, ~, sf_index] = unique(conditions(:,1));
[speed_levels, ~, speed_index] = unique(conditions(:,2));
if numel(sf_levels) ~= 3
    error('Expected three SF levels in %s. Found %s.', stim_tag, mat2str(sf_levels'));
end
if numel(speed_levels) < 2
    error('Need at least two tested speeds to identify speed preference.');
end
if strcmp(speed_axis_scale, 'log') && any(speed_levels <= 0)
    error('Set speed_axis_scale to ''linear'' when a tested speed is nonpositive.');
end

group_sizes = response_detail(selected_run, data_content, 'groupd');
validateattributes(group_sizes, {'numeric'}, {'vector','finite','integer','nonnegative', ...
    'numel',numel(selected_run.group_name)}, '', 'groupd');
group_sizes = double(group_sizes(:)');
unit_area = repelem(reshape(selected_run.group_name, 1, []), group_sizes);
unit_probe = nan(numel(unit_area), 1);
unit_id = nan(numel(unit_area), 1);
if isfield(selected_run, 'group_probe')
    unit_probe = repelem(double(selected_run.group_probe(:)), group_sizes(:));
    for p = unique(unit_probe(:)')
        on_probe = unit_probe == p;
        ids = response_detail(selected_run, data_content, sprintf('probe%d_usedunit_ids', p));
        if ~isempty(ids)
            validateattributes(ids, {'numeric'}, {'vector','real','finite','numel',nnz(on_probe)});
            unit_id(on_probe) = ids(:);
        end
    end
end
used_rows = find(strcmpi(unit_area, 'V1') | strcmpi(unit_area, 'MT'));
used_rows = used_rows(:);
if isempty(used_rows), error('No V1 or MT neurons in the selected response.'); end

seq = selected_run.(data_content);
if isempty(seq), error('No retained trials for %s.', data_content); end
trial_id = reshape([seq.trialId], [], 1);
validateattributes(trial_id, {'numeric'}, {'positive','integer','finite','numel',numel(seq), ...
    '<=',numel(selected_run.condition_index_per_trial_full)}, '', 'trialId');
if numel(unique(trial_id)) ~= numel(seq), error('Duplicate trialId in %s.', data_content); end
source_condition = selected_run.condition_index_per_trial_full(trial_id);
validateattributes(source_condition, {'numeric'}, {'positive','integer','finite','<=',numel(defs)});
trial_condition = physical_condition(source_condition(:));
clear selected_run;

%% Average bins, then repeated trials of each full condition
n_unit = numel(used_rows);
n_trial = numel(seq);
n_condition = size(conditions,1);
trial_mean = zeros(n_unit, n_trial);
valid = false(n_unit, n_trial);
window_scale = zeros(n_unit, 1);
for t = 1:n_trial
    if ~isequal(size(seq(t).y), [numel(unit_area), numel(bin_ms)])
        error('Trial %d: y does not match response-specific unit counts and bin centers.', trial_id(t));
    end
    window = double(seq(t).y(used_rows, use_bins));
    valid(:,t) = all(isfinite(window), 2);
    % A nonfinite window is omitted for this neuron and trial only.
    % Values already replaced with zero upstream are used as stored.
    window(~valid(:,t),:) = 0;
    trial_mean(:,t) = mean(window, 2);
    window_scale = max(window_scale, max(abs(window), [], 2));
end
clear seq window;
membership = sparse((1:n_trial)', trial_condition, ones(n_trial,1), n_trial, n_condition);
condition_trial_count = double(valid) * membership;
condition_mean = (trial_mean * membership) ./ condition_trial_count;

%% Give each available ori x dir combination equal weight across speeds
[~, ~, pair_index] = unique(conditions(:,3:4), 'rows');
n_sf = numel(sf_levels);
n_speed = numel(speed_levels);
mean_response = nan(n_unit, n_sf, n_speed);
n_pairs_used = zeros(n_unit, n_sf);
n_pairs_available = zeros(1, n_sf);
for f = 1:n_sf
    rows = find(sf_index == f);
    lookup = zeros(max(pair_index), n_speed);
    lookup(sub2ind(size(lookup), pair_index(rows), speed_index(rows))) = rows;
    n_pairs_available(f) = nnz(any(lookup > 0, 2));
    % Within an SF, compare speeds using the same ori x dir combinations.
    lookup = lookup(all(lookup > 0, 2),:);
    if isempty(lookup), continue; end
    observed = reshape(condition_trial_count(:,lookup(:)) > 0, n_unit, size(lookup,1), n_speed);
    include_pair = all(observed, 3);
    n_pairs_used(:,f) = sum(include_pair, 2);
    for s = 1:n_speed
        pair_mean = condition_mean(:,lookup(:,s));
        pair_mean(~include_pair) = 0;
        mean_response(:,f,s) = sum(pair_mean, 2) ./ n_pairs_used(:,f);
    end
end

% Treat numerical ties as ties even if summation order differs across speeds.
peak_response = max(mean_response, [], 3);
peak_mask = abs(mean_response - peak_response) <= 16 * eps(window_scale);
[~, preferred_index] = max(peak_mask, [], 3);
has_unique_peak = sum(peak_mask, 3) == 1;
preferred_speed = nan(n_unit, n_sf);
preferred_speed(has_unique_peak) = speed_levels(preferred_index(has_unique_peak));

%% Keep every neuron's results and plot the complete triplets
R = struct();
R.data_file = data_file;
R.stim_tag = stim_tag;
R.data_content = data_content;
R.time_window_ms = time_window_ms;
R.bin_centers_ms = bin_ms(use_bins);
R.trial_ids = trial_id;
R.sf_levels = sf_levels(:)';
R.speed_levels = speed_levels(:)';
R.speed_axis_scale = speed_axis_scale;
R.conditions = array2table(conditions, 'VariableNames', factor_names);
R.conditions.n_trials_retained = full(sum(membership, 1))';
R.n_ori_dir_pairs_available = n_pairs_available;
fprintf('%s | %s | [%g, %g) ms | %d bins, %d retained trials\n', ...
    stim_tag, data_content, time_window_ms(1), time_window_ms(2), numel(use_bins), n_trial);
n_reduced = nnz(n_pairs_used < n_pairs_available);
if n_reduced > 0
    warning('run_preferred_speed_by_sf:IncompleteConditions', ...
        'Matched fewer ori x dir pairs for %d neuron/SF combinations. See R.area(a).n_ori_dir_pairs_used.', n_reduced);
end
for a = 1:numel(area_names)
    mask = strcmpi(unit_area(used_rows), area_names{a});
    rows = used_rows(mask);
    R.area(a).name = area_names{a};
    R.area(a).unit_rows = rows;
    R.area(a).probe = unit_probe(rows);
    R.area(a).unit_id = unit_id(rows);
    R.area(a).condition_mean = condition_mean(mask,:);
    R.area(a).condition_trial_count = condition_trial_count(mask,:);
    R.area(a).n_ori_dir_pairs_used = n_pairs_used(mask,:);
    R.area(a).mean_response = mean_response(mask,:,:);
    R.area(a).peak_mask = peak_mask(mask,:,:);
    R.area(a).preferred_speed = preferred_speed(mask,:);
    R.area(a).plotted = all(has_unique_peak(mask,:), 2);
    fprintf('  %s: %d/%d neurons have unique preferred speeds at all three SFs.\n', ...
        area_names{a}, nnz(R.area(a).plotted), numel(rows));
end
R.figure = plot_preferred_speeds(R, area_colors);

%% Local functions
function value = response_detail(run_data, field, suffix)
% Strategy 6 uses response-specific row metadata. Ordinary data use run-level metadata.
flat = [field '_' suffix];
if isfield(run_data, flat)
    value = run_data.(flat);
elseif isfield(run_data, 'response_details') && isfield(run_data.response_details, field) && ...
        isfield(run_data.response_details.(field), suffix)
    value = run_data.response_details.(field).(suffix);
elseif isfield(run_data, suffix)
    value = run_data.(suffix);
else
    value = [];
end
end

function fig = plot_preferred_speeds(R, colors)
views = {[1 2 3], [1 2], [1 3], [2 3]};
sf_label = arrayfun(@(v) sprintf('Speed (deg/s) at SF %g c/deg', v), ...
    R.sf_levels, 'UniformOutput', false);
speeds = R.speed_levels;
speed_labels = arrayfun(@(v) sprintf('%g', v), speeds, 'UniformOutput', false);
if strcmp(R.speed_axis_scale, 'log')
    span = log(speeds(end)/speeds(1));
    limits = [speeds(1)*exp(-0.10*span), speeds(end)*exp(0.10*span)];
else
    span = speeds(end) - speeds(1);
    limits = [speeds(1)-0.10*span, speeds(end)+0.10*span];
end
fig = figure('Name', 'Preferred speed by spatial frequency', 'Color', 'w', ...
    'Units', 'normalized', 'Position', [0.16 0.06 0.68 0.86]);
layout = tiledlayout(fig, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
caption = sprintf('Preferred speed by SF | %s | %g–%g ms', R.data_content, R.time_window_ms);
title(layout, {caption; 'Marker size shows the number of neurons at a coordinate'}, 'Interpreter', 'none');
for a = 1:numel(R.area)
    A = R.area(a);
    points = A.preferred_speed(A.plotted,:);
    color = colors(a,:);
    for k = 1:numel(views)
        dims = views{k};
        ax = nexttile(layout, 2*(k-1) + a);
        [coords, ~, group] = unique(points(:,dims), 'rows');
        if ~isempty(coords)
            count = accumarray(group, 1);
            marker_area = 24 * sqrt(count);
            if k == 1
                dots = scatter3(ax, coords(:,1), coords(:,2), coords(:,3), marker_area, color, 'filled');
            else
                dots = scatter(ax, coords(:,1), coords(:,2), marker_area, color, 'filled');
            end
            dots.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Neurons', count);
        end
        set(ax, 'XScale',R.speed_axis_scale, 'YScale',R.speed_axis_scale, ...
            'XLim',limits, 'YLim',limits, 'XTick',speeds, 'YTick',speeds, ...
            'XTickLabel',speed_labels, 'YTickLabel',speed_labels, 'TickDir','out');
        xlabel(ax, sf_label{dims(1)});
        ylabel(ax, sf_label{dims(2)});
        grid(ax, 'on');
        box(ax, 'on');
        if k == 1
            set(ax, 'ZScale',R.speed_axis_scale, 'ZLim',limits, 'ZTick',speeds, 'ZTickLabel',speed_labels);
            zlabel(ax, sf_label{dims(3)});
            pbaspect(ax, [1 1 1]);
            view(ax, [-35 25]);
            title(ax, sprintf('%s (%d/%d neurons)', A.name, size(points,1), numel(A.unit_rows)), 'Color', color);
        else
            axis(ax, 'square');
        end
    end
end
end
