%% data_prepar_with_trialshuffle
% Prepare one cell per requested stimTag, in the order listed below.
% Each response is stored once as trials with trialId, T and y (unit x bin).
% For a run r, r.condition_index_per_trial_full([r.raw_fr.trialId]) gives
% the condition of every retained raw_fr trial. r.conditions_full(c) gives
% its stimulus parameters and its original trial_indices.
% Derived fields use <response>_<suffix>. If a name exceeds this MATLAB's
% namelengthmax, look under r.response_details.(response).(suffix).
%
% Each Kilosort folder must contain bined_data_allruns.mat,
% unit_condition_metrics.mat and all_unit_rf_results.mat (unit_rf).
% Site-based RF screening also reads site_rf_results.mat in the probe folder.
% All three output MATs are written to the common CatGT folder. Load the
% variable data_runs from any of them. Both shuffles use the original data.
% For the group shuffle, ri = trial_shuffle_withincondition_info.runs{s};
% m = ri.maps{ri.map_index_by_field.raw_fr}; m.conditions(c) lists the
% target trial_ids_present and a source_trial_ids_by_group matrix. The
% unit shuffle uses source_trial_ids_by_unit. Masks use their response's map.
clc;
clear;

%% User parameters
% Set each path to the actual Kilosort/Phy folder used for this session.
session_id = 'RafiL001p0094_g1';
session_folder = fullfile('I:\MC_np_data', session_id, ['catgt_' session_id]);
probe_ksDirs = { ...
    fullfile(session_folder, [session_id '_imec0'], 'kilosort4_dedup'), ...
    fullfile(session_folder, [session_id '_imec1'], 'kilosort4_dedup')};
% Every probe-area pair is one group, in probe order, then in area order.
pick_area = {{'V1'}, {'MT'}};

% Any exact, unique subset of the upstream tags can be listed here.
stimTag = { ...
    '[dir12_gpl_2_200isi]', ...
    '[MC_200_3_200isi_frame_hsp]'};

fr_max = 1;              % 0 = minimum across conditions, 1 = maximum
fr_threshold = 0.5;      % selected FR >= threshold
dprime_max = 1;          % 0 = minimum across conditions, 1 = maximum
dprime_metric = 'dprime_whole_time';  % 'dprime' or 'dprime_whole_time'
dprime_threshold = 1;  % selected d-prime > threshold
ff_metric = 'weighted';       % 'min', 'max', 'median', or 'weighted' across conditions
ff_threshold = 5;        % selected Fano factor < threshold
use_RF_R2_filter = false;
screen_RF_from_unit = 0; % 1 = use the unit's RF fit R^2, 0 = use its recording site's RF fit R^2
RF_R2_threshold = 0.5;   % R-squared >= threshold when the filter is enabled

% 1: Drop trials containing NaN in any response, jointly across responses.
% 2: Drop trials separately per response; save <response>_kept_trial_ids.
% 3: Keep NaNs, all trials and all selected units.
% 4: Replace NaNs with 0 and save logical <response>_nanmask for every type.
% 5: Drop units containing NaN in any response, jointly across responses.
% 6: Drop units separately per response; save per-response probe cluster IDs.
nan_trial_strategy = 4;
trial_shuffle_random_seed = [];  % [] for a fresh seed, integer to reproduce

%% Prepare selected runs
validateattributes(fr_max, {'numeric','logical'}, {'real','scalar','binary'});
validateattributes(dprime_max, {'numeric','logical'}, {'real','scalar','binary'});
validateattributes(use_RF_R2_filter, {'numeric','logical'}, {'real','scalar','binary'});
validateattributes(screen_RF_from_unit, {'numeric','logical'}, {'real','scalar','binary'});
validateattributes(fr_threshold, {'numeric'}, {'real','scalar','finite'});
validateattributes(ff_threshold, {'numeric'}, {'real','scalar','finite'});
validateattributes(dprime_threshold, {'numeric'}, {'real','scalar','finite'});
validateattributes(RF_R2_threshold, {'numeric'}, {'real','scalar','finite'});
validateattributes(nan_trial_strategy, {'numeric'}, ...
    {'real','integer','scalar','>=',1,'<=',6});
if ~isempty(trial_shuffle_random_seed)
    validateattributes(trial_shuffle_random_seed, {'numeric'}, ...
        {'real','integer','scalar','>=',0,'<=',2^32-1});
end
if ~any(strcmp(dprime_metric, {'dprime','dprime_whole_time'}))
    error('dprime_metric must be dprime or dprime_whole_time.');
end
if isstring(ff_metric) && isscalar(ff_metric)
    ff_metric = char(ff_metric);
end
if ~ischar(ff_metric) || ~isrow(ff_metric) || ...
        ~any(strcmp(ff_metric, {'min','max','median','weighted'}))
    error('ff_metric must be min, max, median, or weighted.');
end
if ~iscell(probe_ksDirs) || isempty(probe_ksDirs)
    error('Set probe_ksDirs to one or more Kilosort folders.');
end
pick_area = normalize_pick_area(pick_area, numel(probe_ksDirs));
if isstring(stimTag), stimTag = cellstr(stimTag); end
if ischar(stimTag), stimTag = {stimTag}; end
if ~iscell(stimTag) || isempty(stimTag)
    error('stimTag must contain one or more run tags.');
end
for s = 1:numel(stimTag)
    tag = stimTag{s};
    if isstring(tag) && isscalar(tag), tag = char(tag); end
    if ~ischar(tag) || ~isrow(tag) || isempty(tag)
        error('Each entry of stimTag must be one nonempty run tag.');
    end
    stimTag{s} = tag;
end
if numel(unique(stimTag)) ~= numel(stimTag)
    error('stimTag must contain one or more unique, nonempty run tags.');
end
settings = struct('fr_threshold',fr_threshold, 'fr_max',fr_max, ...
    'ff_threshold',ff_threshold, 'ff_metric',ff_metric, 'dprime_metric',char(dprime_metric), ...
    'dprime_threshold',dprime_threshold, 'dprime_max',dprime_max, ...
    'use_RF_R2_filter',logical(use_RF_R2_filter), 'screen_RF_from_unit',screen_RF_from_unit, ...
    'RF_R2_threshold',RF_R2_threshold, ...
    'nan_trial_strategy',nan_trial_strategy);
catgt_folder = get_common_catgt_folder(probe_ksDirs);
data_runs = cell(numel(stimTag), 1);
for s = 1:numel(stimTag)
    fprintf('\nPreparing run %d/%d  %s\n', s, numel(stimTag), stimTag{s});
    data_runs{s} = prepare_one_run(probe_ksDirs, pick_area, stimTag{s}, settings);
end
write_outputs(data_runs, catgt_folder, trial_shuffle_random_seed);

%% Run assembly and NaN handling
function out = prepare_one_run(ks_dirs, areas, tag, settings)
n_probe = numel(ks_dirs);
probes = cell(n_probe,1);
signals = cell(n_probe,1);
for p = 1:n_probe
    [probes{p}, signals{p}] = read_probe(ks_dirs{p}, areas{p}, tag, settings);
    if p > 1
        check_probe_alignment(probes{1}, probes{p}, tag, p-1);
    end
end
ref = probes{1};
data_fields = ref.data_fields;
n_trial = numel(ref.labels);
out = settings;
out.stim_tag = tag;
out.analysis_window = ref.analysis_window;
out.bin_size = ref.bin_size;
out.bin_edges = ref.bin_edges;
out.bin_centers = ref.bin_centers;
if isfield(ref, 'gaussian_sigma_ms')
    out.gaussian_sigma_ms = ref.gaussian_sigma_ms;
end
out.data_fields = data_fields;
out.condition_fields = ref.condition_fields;
out.condition_index_per_trial_full = ref.labels;
out.conditions_full = ref.conditions;
out.n_trials_full = n_trial;
out.group_name = [areas{:}];
group_sizes = cellfun(@(p) p.groupd, probes, 'UniformOutput',false);
groupd = [group_sizes{:}];
out.group_probe = repelem(0:n_probe-1, cellfun(@numel,areas(:)'));
fprintf('  Selected units per probe-area group: %s\n', mat2str(groupd));

strategy = settings.nan_trial_strategy;
keep_trial = true(1,n_trial);
keep_neuron = true(sum(groupd),1);
% Only the joint-deletion strategies need a pass over all data types first.
if strategy == 1 || strategy == 5
    offset = 0;
    for p = 1:n_probe
        rows = offset + (1:numel(probes{p}.used_unit_ids))';
        for k = 1:numel(data_fields)
            X = signals{p}.(data_fields{k});
            if strategy == 1
                keep_trial = keep_trial & ~get_bad_trial_mask(X);
            else
                keep_neuron(rows) = keep_neuron(rows) & ~get_bad_neuron_mask(X);
            end
        end
        offset = offset + numel(rows);
    end
    clear X;
end
if strategy ~= 2
    out.kept_trial_ids_global = reshape(find(keep_trial),1,[]);
end
if strategy ~= 6
    if strategy == 5
        require_some_neurons(keep_neuron, tag, 'all responses');
        [meta, global_groupd] = update_probe_metadata_after_neuron_removal( ...
            probes, groupd, keep_neuron);
        out.kept_neuron_global = reshape(find(keep_neuron),1,[]);
        warn_empty_groups(global_groupd, out.group_name, out.group_probe, tag, 'all responses');
    else
        meta = probes;
        global_groupd = groupd;
    end
    out.groupd = global_groupd;
    out = store_probe_unit_metadata(out, meta, '');
end

for k = 1:numel(data_fields)
    f = data_fields{k};
    parts = cell(n_probe,1);
    for p = 1:n_probe
        parts{p} = signals{p}.(f);
        signals{p}.(f) = [];  % release this probe array after concatenation
    end
    X = cat(1,parts{:});
    clear parts;
    if strategy == 2
        ids = reshape(find(~get_bad_trial_mask(X)),1,[]);
        out = set_response_detail(out, f, 'kept_trial_ids', ids);
    else
        ids = out.kept_trial_ids_global;
    end
    switch strategy
        case 4
            mask = isnan(X);
            n_replaced = nnz(mask);
            if n_replaced > 0
                fprintf('  %s | %s | NaN -> 0: %d values\n', tag, f, n_replaced);
                X(mask) = 0;
            end
            out = set_response_detail(out, f, 'nanmask', build_trial_struct_array(mask, ids));
            clear mask;
        case 5
            X = X(keep_neuron,:,:);
        case 6
            keep = ~get_bad_neuron_mask(X);
            require_some_neurons(keep, tag, f);
            [meta, field_groupd] = update_probe_metadata_after_neuron_removal( ...
                probes, groupd, keep);
            warn_empty_groups(field_groupd, out.group_name, out.group_probe, tag, f);
            out = set_response_detail(out, f, 'groupd', field_groupd);
            out = set_response_detail(out, f, 'kept_neuron_global', reshape(find(keep),1,[]));
            out = store_probe_unit_metadata(out, meta, f);
            X = X(keep,:,:);
    end
    out.(f) = build_trial_struct_array(X, ids);
    clear X;
end
end

function require_some_neurons(keep, tag, response)
if ~any(keep)
    error('No neurons remain after NaN removal for %s, %s.', tag, response);
end
end

function warn_empty_groups(groupd, names, probe_ids, tag, context)
for g = find(groupd(:)' == 0)
    warning('No units remain for probe %d / %s in %s (%s).', ...
        probe_ids(g), names{g}, tag, context);
end
end

%% Read one probe and select units
function [probe, signals] = read_probe(ks_dir, areas, tag, settings)
metrics = load_tagged_entry(ks_dir, 'unit_condition_metrics', tag);
selected = select_units(metrics, settings, tag);
clear metrics;
b = load_tagged_entry(ks_dir, 'bined_data_allruns', tag);
rf_file = fullfile(ks_dir, 'all_unit_rf_results.mat');
rf = load(rf_file, 'unit_rf');
if ~isfield(rf, 'unit_rf')
    error('unit_rf is missing in %s.', rf_file);
end
[rf_ids, rf_depth, rf_area] = get_all_unit_rf_metadata(rf.unit_rf, rf_file);
[found, irf] = ismember(selected, rf_ids);
if ~all(found)
    error('Selected unit IDs missing from %s: %s', rf_file, mat2str(selected(~found)'));
end
binned_ids = b.unit_ids(:);
if numel(unique(binned_ids)) ~= numel(binned_ids) || any(~isfinite(binned_ids))
    error('Binned unit_ids must be finite and unique in %s, %s.', ks_dir, tag);
end
% Only the metric-selected units in requested areas need an RF decision.
area_per_unit = rf_area(irf);
eligible = ismember(area_per_unit, areas);
if settings.use_RF_R2_filter && any(eligible)
    unit_rows = irf(eligible);
    if settings.screen_RF_from_unit
        unit_r2 = get_fit_r2(rf.unit_rf, numel(rf_ids), 'unit_rf', rf_file);
        screening_r2 = unit_r2(unit_rows);
    else
        screening_r2 = get_site_r2_for_units(rf.unit_rf, unit_rows, ks_dir);
    end
    eligible(eligible) = isfinite(screening_r2) & screening_r2 >= settings.RF_R2_threshold;
end
clear rf;

% Preserve probe order, requested area order, then input cluster order.
in_area = cell(1,numel(areas));
for a = 1:numel(areas)
    name = areas{a};
    if ~any(strcmp(rf_area, name))
        error('Requested area %s is missing from %s.', name, rf_file);
    end
    keep = eligible & strcmp(area_per_unit, name);
    in_area{a} = reshape(find(keep),[],1);
    if isempty(in_area{a})
        warning('No units passed selection for %s in %s, %s.', name, ks_dir, tag);
    end
end
order = vertcat(in_area{:});
probe.groupd = cellfun(@numel,in_area);
probe.used_unit_ids = selected(order);
probe.used_unit_depth_um = rf_depth(irf(order));
probe.used_unit_groupname = rf_area(irf(order));
[found, rows] = ismember(probe.used_unit_ids, binned_ids);
if ~all(found)
    error('Selected unit IDs missing from binned data in %s, %s: %s', ...
        ks_dir, tag, mat2str(probe.used_unit_ids(~found)'));
end

probe.analysis_window = b.analysis_window;
probe.bin_size = b.bin_size;
probe.bin_edges = b.bin_edges;
probe.bin_centers = b.bin_centers;
if isfield(b, 'gaussian_sigma_ms')
    probe.gaussian_sigma_ms = b.gaussian_sigma_ms;
end
probe.labels = b.condition_index_per_trial(:);
probe.condition_fields = b.condition_fields;
probe.conditions = b.conditions;
% MC run names in this project contain the token MC (e.g. [MC_200_...]).
if ~isempty(regexpi(tag, '(^|[^a-z0-9])MC([^a-z0-9]|$)', 'once'))
    drop = {'paraspeed','paraori','paradir'};
    probe.condition_fields = probe.condition_fields(~ismember(probe.condition_fields, drop));
    present = drop(isfield(probe.conditions, drop));
    if ~isempty(present)
        probe.conditions = rmfield(probe.conditions, present);
    end
end
if ~isnumeric(probe.labels) || any(~isfinite(probe.labels) | ...
        probe.labels ~= fix(probe.labels) | probe.labels < 1 | ...
        probe.labels > numel(probe.conditions))
    error('Invalid condition index in %s, %s.', ks_dir, tag);
end
for c = 1:numel(probe.conditions)
    ids = probe.conditions(c).trial_indices(:);
    expected = find(probe.labels == c);
    if ~isequal(sort(double(ids(:))), double(expected(:)))
        error('trial_indices disagree with condition %d labels in %s, %s.', c, ks_dir, tag);
    end
end
probe.data_fields = response_fields(b, ks_dir, tag);
signals = struct();
for k = 1:numel(probe.data_fields)
    f = probe.data_fields{k};
    values = b.(f);
    b.(f) = [];
    signals.(f) = values(rows,:,:);
end
end

function entry = load_tagged_entry(ks_dir, var_name, tag)
path = fullfile(ks_dir, [var_name '.mat']);
s = load(path, var_name);
if ~isfield(s, var_name) || ~iscell(s.(var_name))
    error('Expected a cell array named %s in %s.', var_name, path);
end
entries = s.(var_name);
tags = cellfun(@(r) r.stim_tag, entries, 'UniformOutput',false);
idx = find(strcmp(tags,tag));
if numel(idx) ~= 1
    error('Expected exactly one entry for %s in %s; found %d.', tag, path, numel(idx));
end
entry = entries{idx};
end

function ids = select_units(m, s, tag)
extrema = {'min_', 'max_'};
fr_field = [extrema{1+double(s.fr_max)} 'fr_stim'];
dp_field = [extrema{1+double(s.dprime_max)} s.dprime_metric];
ff_field = [s.ff_metric '_fano_factor'];
if ~isfield(m, ff_field)
    error(['Missing unit_condition_metrics field %s for %s (ff_metric = %s). ' ...
        'Run unit_statistic_by_condition.m to update the metrics.'], ff_field, tag, s.ff_metric);
end
required = {'unit_ids', fr_field, dp_field};
if ~all(isfield(m, required))
    error('Missing unit_condition_metrics field(s) for %s: %s', ...
        tag, strjoin(required(~isfield(m,required)), ', '));
end
ids = m.unit_ids(:);
fr = m.(fr_field);
dp = m.(dp_field);
ff = m.(ff_field);
fr = fr(:); dp = dp(:); ff = ff(:);
if numel(unique(ids)) ~= numel(ids) || any(~isfinite(ids)) || ...
        numel(ids) ~= numel(fr) || numel(ids) ~= numel(dp) || numel(ids) ~= numel(ff)
    error('Inconsistent unit IDs or metric lengths for %s.', tag);
end
keep = isfinite(fr) & isfinite(dp) & isfinite(ff) & ...
    fr >= s.fr_threshold & dp > s.dprime_threshold & ff < s.ff_threshold;
ids = ids(keep);
end

function fields = response_fields(b, ks_dir, tag)
% In the upstream format all responses have unit x trial x bin axes. MATLAB
% omits a trailing singleton dimension when a run has only one time bin.
metadata = {'stim_tag','run_index','unit_ids','unit_depth_um','unit_channel', ...
    'analysis_window','bin_size','gaussian_sigma_ms','bin_edges','bin_centers', ...
    'condition_fields','condition_index_per_trial','conditions'};
names = fieldnames(b);
names = names(~ismember(names,metadata));
expected = [numel(b.unit_ids), numel(b.condition_index_per_trial), numel(b.bin_centers)];
use = false(size(names));
for k = 1:numel(names)
    name = names{k};
    X = b.(name);
    use(k) = (isnumeric(X) || islogical(X)) && ndims(X) <= 3 && ...
        isequal([size(X,1), size(X,2), size(X,3)], expected);
    if ~use(k) && startsWith(name, {'raw_','z_','demean_'})
        error('Binned response %s in %s, %s must have shape %s.', ...
            name, ks_dir, tag, mat2str(expected));
    end
end
fields = reshape(names(use),1,[]);
if ~ismember('raw_count', fields)
    error('A unit x trial x bin raw_count field is required in %s, %s.', ks_dir, tag);
end
end

function check_probe_alignment(ref, cur, tag, probe_id)
same_time = isequal(ref.analysis_window(:),cur.analysis_window(:)) && ...
    isequal(ref.bin_size,cur.bin_size) && isequal(ref.bin_edges(:),cur.bin_edges(:)) && ...
    isequal(ref.bin_centers(:),cur.bin_centers(:));
has_sigma = isfield(ref,'gaussian_sigma_ms');
if ~same_time || has_sigma ~= isfield(cur,'gaussian_sigma_ms') || ...
        (has_sigma && ~isequal(ref.gaussian_sigma_ms,cur.gaussian_sigma_ms))
    error('Time bins, analysis window or smoothing differ for %s, probe %d.', tag, probe_id);
end
if ~isequal(sort(ref.data_fields), sort(cur.data_fields))
    error('Response fields differ for %s, probe %d.', tag, probe_id);
end
% trial_indices were checked against the label vector in each probe.
a = ref.conditions(:);
b = cur.conditions(:);
if isfield(a,'trial_indices'), a = rmfield(a,'trial_indices'); end
if isfield(b,'trial_indices'), b = rmfield(b,'trial_indices'); end
if ~isequal(ref.labels,cur.labels) || ...
        ~isequal(sort(ref.condition_fields(:)),sort(cur.condition_fields(:))) || ...
        ~isequaln(orderfields(a),orderfields(b))
    error('Trial labels or stimulus parameters differ for %s, probe %d.', tag, probe_id);
end
end

%% Write three MAT files, generating each control directly from the original
function write_outputs(data_runs, folder, seed)
names = {'data_runs.mat', 'data_runs_trialshuffled_withincondition.mat', ...
    'data_runs_trialshuffled_unit_independently_withincondition.mat'};
% Complete all calculations and saves before replacing the named files.
staging = tempname(folder);
[ok, msg] = mkdir(staging);
if ~ok, error('Cannot create output directory: %s', msg); end
cleanup = onCleanup(@() rmdir(staging,'s')); %#ok<NASGU>
original_file = fullfile(folder,names{1});
fprintf('\nWriting original and shuffled data in %s\n', folder);
save(fullfile(staging,names{1}), 'data_runs', '-v7.3');
if isempty(seed)
    rng('shuffle');
else
    rng(double(seed),'twister');
end
% Initialize the stream once. The second call draws fresh permutations
% and takes its responses and trial IDs from the same original data_runs.
write_one_shuffle(data_runs, 'group', seed, original_file, folder, staging, names{2});
write_one_shuffle(data_runs, 'unit', seed, original_file, folder, staging, names{3});
for k = 1:numel(names)
    destination = fullfile(folder,names{k});
    [ok, msg] = movefile(fullfile(staging,names{k}), destination, 'f');
    if ~ok, error('Cannot publish %s: %s', destination, msg); end
    fprintf('  Saved %s\n', destination);
end
end

function write_one_shuffle(original, mode, seed, source_file, folder, staging, name)
info.mode = mode;
info.source_file = source_file;
info.output_file = fullfile(folder,name);
info.random_seed = seed;
info.rng_state_before_shuffle = rng;
info.runs = cell(size(original));
data_runs = cell(size(original));
for s = 1:numel(original)
    fprintf('  %s shuffle  %s\n', mode, original{s}.stim_tag);
    [data_runs{s}, info.runs{s}] = shuffle_run(original{s}, mode);
end
info.rng_state_after_shuffle = rng;
if strcmp(mode,'group')
    trial_shuffle_withincondition_info = info; %#ok<NASGU>
    save(fullfile(staging,name), 'data_runs','trial_shuffle_withincondition_info','-v7.3');
else
    trial_shuffle_unit_independently_withincondition_info = info; %#ok<NASGU>
    save(fullfile(staging,name), 'data_runs', ...
        'trial_shuffle_unit_independently_withincondition_info','-v7.3');
end
end

function [out, info] = shuffle_run(original, mode)
out = original;
info.stim_tag = original.stim_tag;
info.maps = {};
info.map_index_by_field = struct();
for k = 1:numel(original.data_fields)
    f = original.data_fields{k};
    trials = original.(f);
    trial_ids = reshape([trials.trialId],1,[]);
    if original.nan_trial_strategy == 6
        groupd = get_response_detail(original, f, 'groupd');
    else
        groupd = original.groupd;
    end
    if strcmp(mode,'group')
        % Each selected group shares one permutation among all its rows.
        entity_ids = 1:numel(groupd);
        entity_for_row = repelem(entity_ids,groupd);
    else
        % A layout is identified by actual retained rows, even when two
        % fields have the same number of rows but retained different units.
        if original.nan_trial_strategy == 6
            entity_ids = get_response_detail(original, f, 'kept_neuron_global');
        elseif original.nan_trial_strategy == 5
            entity_ids = original.kept_neuron_global;
        else
            entity_ids = 1:sum(groupd);
        end
        entity_for_row = 1:numel(entity_ids);
    end
    map_idx = 1;
    while map_idx <= numel(info.maps)
        m = info.maps{map_idx};
        if isequal(m.trial_ids,trial_ids) && isequal(m.entity_ids,entity_ids)
            break;
        end
        map_idx = map_idx + 1;
    end
    if map_idx > numel(info.maps)
        info.maps{map_idx} = make_shuffle_map(original, trial_ids, entity_ids, mode);
    end
    map = info.maps{map_idx};
    info.map_index_by_field.(f) = map_idx;
    out.(f) = apply_shuffle(trials, map, entity_for_row, mode);
    if original.nan_trial_strategy == 4
        mask = get_response_detail(original, f, 'nanmask');
        out = set_response_detail(out, f, 'nanmask', apply_shuffle(mask, map, entity_for_row, mode));
    end
end
end

function map = make_shuffle_map(run, trial_ids, entity_ids, mode)
% map_index_by_field selects one map for every compatible response and mask.
% For each condition, columns follow trial_ids_present; each matrix entry
% is the source trialId in the original data. Rows follow the group order
% (group mode) or that response's retained neuron order (unit mode).
map.trial_ids = trial_ids;
map.entity_ids = entity_ids;
source_field = ['source_trial_ids_by_' mode];
labels = run.condition_index_per_trial_full(trial_ids);
n_condition = numel(run.conditions_full);
map.conditions = repmat(struct('condition_index',[], 'trial_ids_present',[], ...
    source_field,[]), 1,n_condition);
for c = 1:n_condition
    ids = reshape(trial_ids(labels == c),1,[]);
    n = numel(ids);
    source_ids = repmat(ids,numel(entity_ids),1);
    if n > 1
        for e = 1:numel(entity_ids)
            source_ids(e,:) = ids(randperm(n));
        end
    end
    map.conditions(c).condition_index = c;
    map.conditions(c).trial_ids_present = ids;
    map.conditions(c).(source_field) = source_ids;
end
end

function out = apply_shuffle(trials, map, entity_for_row, mode)
out = trials;
n_unit = numel(entity_for_row);
if isempty(trials) || n_unit == 0, return; end
n_bin = trials(1).T;
source_field = ['source_trial_ids_by_' mode];
position = zeros(1,max(map.trial_ids));
position(map.trial_ids) = 1:numel(trials);
for c = 1:numel(map.conditions)
    condition = map.conditions(c);
    ids = condition.trial_ids_present;
    n = numel(ids);
    if n < 2, continue; end
    target = position(ids);
    [~, source_local] = ismember(condition.(source_field), ids);
    % Each column is one complete time course. Within each trial, columns
    % follow neuron order. Select a source trial separately for each row.
    block = cat(3,trials(target).y);  % unit x time bin x trial
    traces = reshape(permute(block,[2 1 3]), n_bin,n_unit*n);
    columns = (1:n_unit)' + n_unit * (source_local(entity_for_row,:) - 1);
    picked = reshape(traces(:,columns(:)),n_bin,n_unit,n);
    for j = 1:n
        out(target(j)).y = picked(:,:,j).';
    end
end
end

%% Area metadata and trial indexing
function pick_area = normalize_pick_area(pick_area, nProbe)
if ~iscell(pick_area) || numel(pick_area) ~= nProbe
    error('pick_area must be a cell array with one entry per probe_ksDirs entry.');
end
pick_area = pick_area(:);
for p = 1:nProbe
    raw = pick_area{p};
    if ischar(raw)
        raw = {raw};
    elseif isstring(raw)
        raw = cellstr(raw(:));
    elseif iscell(raw)
        raw = raw(:);
    else
        error('pick_area{%d} must contain area names as text.', p);
    end

    if isempty(raw)
        error('pick_area{%d} must contain at least one area name.', p);
    end
    names = cell(1, numel(raw));
    for a = 1:numel(raw)
        value = raw{a};
        if isstring(value) && isscalar(value)
            value = char(value);
        end
        if ~ischar(value) || isempty(strtrim(value))
            error('pick_area{%d}{%d} must be one nonempty area name.', p, a);
        end
        names{a} = strtrim(value);
    end
    if numel(unique(names)) ~= numel(names)
        error('pick_area{%d} contains duplicate area names.', p);
    end
    pick_area{p} = names;
end
end

function [unit_ids, unit_depth_um, area_name] = ...
        get_all_unit_rf_metadata(unit_rf, rf_file)
required_fields = {'unit_ids', 'unit_depth_um', 'area_name'};
for k = 1:numel(required_fields)
    f = required_fields{k};
    if ~isfield(unit_rf, f)
        error('unit_rf.%s is missing in %s', f, rf_file);
    end
end
unit_ids = unit_rf.unit_ids(:);
unit_depth_um = double(unit_rf.unit_depth_um(:));
area_name = normalize_unit_groupname(unit_rf.area_name, rf_file);
nUnit = numel(unit_ids);
if numel(unit_depth_um) ~= nUnit || numel(area_name) ~= nUnit
    error('unit_rf unit_ids/depth/area_name lengths do not match in %s.', rf_file);
end
if ~isnumeric(unit_ids) || any(~isfinite(double(unit_ids))) || ...
        numel(unique(unit_ids)) ~= nUnit
    error('unit_rf.unit_ids must be finite and unique in %s', rf_file);
end
if any(~isfinite(unit_depth_um))
    bad_idx = find(~isfinite(unit_depth_um));
    show_idx = bad_idx(1:min(20, numel(bad_idx)));
    error(['NaN/Inf unit_rf.unit_depth_um found in %s. Affected unit_ids ' ...
        '(up to 20): %s'], ...
        rf_file, mat2str(double(unit_ids(show_idx))'));
end
end

function r2 = get_site_r2_for_units(unit_rf, unit_rows, ks_dir)
probe_dir = fileparts(ks_dir);
site_file = fullfile(probe_dir, 'site_rf_results.mat');
unit_ids = unit_rf.unit_ids(unit_rows);
if ~isfield(unit_rf,'unit_channel') || ~isnumeric(unit_rf.unit_channel) || ...
        ~isreal(unit_rf.unit_channel) || ~isvector(unit_rf.unit_channel) || ...
        numel(unit_rf.unit_channel) ~= numel(unit_rf.unit_ids)
    example_ids = unit_ids(1:min(20,numel(unit_ids)));
    error(['Phy channel unavailable for RF site matching in %s. Expected one ' ...
        'unit_rf.unit_channel per cluster ID. Candidate IDs (up to 20): %s.'], ...
        ks_dir, mat2str(example_ids(:)'));
end
all_channels = double(unit_rf.unit_channel(:));
channels = all_channels(unit_rows);
invalid = find(~isfinite(channels) | channels < 0 | channels ~= fix(channels), 1);
if ~isempty(invalid)
    error('Invalid Phy channel %g for unit %g in %s.', ...
        channels(invalid), unit_ids(invalid), ks_dir);
end

file_data = load(site_file, 'site_rf');
if ~isfield(file_data,'site_rf') || ~isstruct(file_data.site_rf) || ...
        ~isscalar(file_data.site_rf) || ~isfield(file_data.site_rf,'site_ids')
    error('Expected site_rf.site_ids in %s.', site_file);
end
site_rf = file_data.site_rf;
if isfield(unit_rf,'probe_idx') && isfield(site_rf,'probe_idx') && ...
        ~isequal(double(unit_rf.probe_idx), double(site_rf.probe_idx))
    error('Probe IDs disagree between %s and %s.', ks_dir, site_file);
end
site_ids = site_rf.site_ids;
if ~isnumeric(site_ids) || ~isreal(site_ids) || (~isempty(site_ids) && ~isvector(site_ids))
    error('Expected a vector of acquisition channel IDs in %s.', site_file);
end
site_ids = double(site_ids(:)); % zero-based IDs in the same order as site_rf.fit.rsquare
if any(~isfinite(site_ids) | site_ids < 0 | site_ids ~= fix(site_ids))
    error('Invalid acquisition channel ID in %s.', site_file);
end
% Match by channel ID. Several units may legitimately use the same site row.
[found, site_rows] = ismember(channels, site_ids);
sorted_ids = sort(site_ids);
repeated_ids = sorted_ids(find(diff(sorted_ids) == 0));
bad = find(~found | ismember(channels, repeated_ids), 1);
if ~isempty(bad)
    error(['Unit %g, Phy channel %g matched %d site IDs in %s. ' ...
        'Exactly one site is required.'], unit_ids(bad), channels(bad), ...
        nnz(site_ids == channels(bad)), site_file);
end
site_r2 = get_fit_r2(site_rf, numel(site_ids), 'site_rf', site_file);
r2 = site_r2(site_rows);
end

function r2 = get_fit_r2(result, n_expected, var_name, path)
if ~isfield(result,'fit') || ~isstruct(result.fit) || ~isscalar(result.fit) || ...
        ~isfield(result.fit,'rsquare')
    error('%s.fit.rsquare is missing in %s.', var_name, path);
end
r2 = result.fit.rsquare;
if ~isnumeric(r2) || ~isreal(r2) || (~isempty(r2) && ~isvector(r2)) || numel(r2) ~= n_expected
    error('Expected %d R-squared values in %s.fit.rsquare in %s.', n_expected, var_name, path);
end
r2 = double(r2(:));
end

function names = normalize_unit_groupname(raw_names, source_file)
if isstring(raw_names)
    raw_names = cellstr(raw_names(:));
elseif ischar(raw_names)
    raw_names = cellstr(raw_names);
elseif iscell(raw_names)
    raw_names = raw_names(:);
else
    error('unit_rf.area_name has unsupported type in %s', source_file);
end
names = cell(numel(raw_names), 1);
for k = 1:numel(raw_names)
    value = raw_names{k};
    if isstring(value) && isscalar(value)
        value = char(value);
    end
    if ~ischar(value) || isempty(strtrim(value))
        error('Invalid unit_rf.area_name at row %d in %s', k, source_file);
    end
    names{k} = strtrim(value);
end
end

function bad_trial = get_bad_trial_mask(X)
bad_trial = squeeze(any(any(isnan(X), 1), 3));
bad_trial = reshape(bad_trial, 1, []);
end

function S = build_trial_struct_array(X, keep_trial_ids)
nKeep = numel(keep_trial_ids);
nUnit = size(X, 1);
nBin = size(X, 3);
S = repmat(struct('trialId', [], 'T', [], 'y', []), 1, nKeep);

for i = 1:nKeep
    tr = keep_trial_ids(i);
    S(i).trialId = tr;
    S(i).T = nBin;
    S(i).y = reshape(X(:, tr, :), nUnit, nBin);
end
end

function catgt_folder = get_common_catgt_folder(probe_ksDirs)
catgt_list = cell(numel(probe_ksDirs), 1);
for i = 1:numel(probe_ksDirs)
    ksDir = probe_ksDirs{i};
    probe_folder = fileparts(ksDir);
    catgt_folder_i = fileparts(probe_folder);
    catgt_list{i} = catgt_folder_i;
end
catgt_folder = catgt_list{1};
for i = 2:numel(catgt_list)
    if ~strcmp(catgt_folder, catgt_list{i})
        error(['All probe kilosort folders must belong to the same CatGT folder.\n' ...
               'Got:\n%s\n%s'], catgt_folder, catgt_list{i});
    end
end
end

function bad_neuron = get_bad_neuron_mask(X)
bad_neuron = squeeze(any(any(isnan(X), 2), 3));
bad_neuron = bad_neuron(:);
end

function out = store_probe_unit_metadata(out, probe_metadata, field_prefix)
for p = 1:numel(probe_metadata)
    ids = probe_metadata{p}.used_unit_ids(:);
    depth = double(probe_metadata{p}.used_unit_depth_um(:));
    groupname = probe_metadata{p}.used_unit_groupname(:);

    if numel(depth) ~= numel(ids) || numel(groupname) ~= numel(ids)
        error(['Probe %d used-unit IDs, depth, and groupname must have ' ...
            'the same length.'], p-1);
    end
    base = sprintf('probe%d_', p-1);
    out = set_response_detail(out, field_prefix, [base 'usedunit_ids'], ids);
    out = set_response_detail(out, field_prefix, [base 'usedunit_depth_um'], depth);
    out = set_response_detail(out, field_prefix, [base 'usedunit_groupname'], groupname);
end
end

function r = set_response_detail(r, f, suffix, value)
if isempty(f)
    r.(suffix) = value;
elseif numel(f) + 1 + numel(suffix) <= namelengthmax
    r.([f '_' suffix]) = value;
else
    r.response_details.(f).(suffix) = value;
end
end

function value = get_response_detail(r, f, suffix)
if numel(f) + 1 + numel(suffix) <= namelengthmax
    value = r.([f '_' suffix]);
else
    value = r.response_details.(f).(suffix);
end
end

function [new_probe_metadata, new_groupd] = ...
        update_probe_metadata_after_neuron_removal( ...
        probe_data, old_groupd, keep_neuron)
keep_neuron = logical(keep_neuron(:));
if numel(keep_neuron) ~= sum(old_groupd)
    error('keep_neuron length does not match sum(old_groupd).');
end
new_groupd = zeros(size(old_groupd));
row_start = 1;
for g = 1:numel(old_groupd)
    row_end = row_start + old_groupd(g) - 1;
    new_groupd(g) = sum(keep_neuron(row_start:row_end));
    row_start = row_end + 1;
end

new_probe_metadata = cell(numel(probe_data), 1);
row_start = 1;
for p = 1:numel(probe_data)
    ids = probe_data{p}.used_unit_ids(:);
    depth = double(probe_data{p}.used_unit_depth_um(:));
    groupname = probe_data{p}.used_unit_groupname(:);
    nProbeUnit = numel(ids);
    if numel(depth) ~= nProbeUnit || numel(groupname) ~= nProbeUnit
        error(['Probe %d used-unit IDs, depth, and groupname must have ' ...
            'the same length before neuron removal.'], p-1);
    end

    row_end = row_start + nProbeUnit - 1;
    this_keep = keep_neuron(row_start:row_end);
    this_meta = struct();
    this_meta.used_unit_ids = ids(this_keep);
    this_meta.used_unit_depth_um = depth(this_keep);
    this_meta.used_unit_groupname = groupname(this_keep);
    new_probe_metadata{p} = this_meta;

    row_start = row_end + 1;
end

if row_start - 1 ~= numel(keep_neuron)
    error('Probe metadata row count does not match keep_neuron length.');
end
end
