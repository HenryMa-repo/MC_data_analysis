%% =========================================================================
% GPL_analysis_by_area
%
% Purpose:
% Analyze a grating/plaid direction-tuning run after first restricting the
% analysis to explicitly mapped model groups in a separate target run.
%
% Main steps:
% 1. The user specifies one probe ID and one area name for every model group.
%    Array position is the model-group index used by DLAG/reconstruction.
% 2. Validate that this mapping exactly matches target_run.group_probe and
%    target_run.group_name in data_runs.mat.
% 3. Read the selected unit IDs and per-unit area names for each probe, then
%    keep only the units belonging to the mapped area of each model group.
% 4. Load each probe/kilosort GPL run only once and analyze every requested
%    model group belonging to that probe.
% 5. Keep only the group-selected target units that also exist in the GPL run.
% 6. Average raw_fr across bins to obtain one mean firing rate per trial.
% 7. Compute grating and plaid direction tuning curves (mean, SD, SEM).
% 8. Optionally load a matching spontaneous/baseline data file.
% 9. Compute grating DI and vector-based OSI, with optional baseline subtraction.
% 10. Build pattern and component predictions for the plaid tuning curve.
% 11. Compute ordinary correlations, partial correlations, Fisher Z values,
%    pattern index PI = Zp - Zc, and pattern/component classification.
% 12. Plot raw or baseline-subtracted tuning, matching subtract_spontaneous.
% 13. Label grating panels with model-local ID, DI and OSI; plaid with ID, PI.
% 14. Optionally plot cells in one inclusive OSI range, separately per group.
% 15. Save the original MAT and each PNG/FIG independently, if requested.
%
% Stimulus-design handling:
% - The number and spacing of grating/plaid directions are read from data.
% - The plaid component separation is detected automatically from the
%   stored plaid dir1 and dir2 values. Swapping dir1 and dir2 is allowed.
% - For detected separation alpha, the component predictor is
%       C(theta) = G(theta - alpha/2) + G(theta + alpha/2)
% - Pattern/component predictions and DI require exact measured grating
%   directions. This script never interpolates missing directions; it
%   raises an error instead.
%
% Required input in each kilosort folder:
% - bined_data_allruns.mat
%
% Required input in the shared CatGT folder:
% - data_runs.mat
%
% Main output in each kilosort folder:
% - unit_gpl_results.mat
% - unit_gpl_results_sponsub.mat, when subtract_spontaneous = true
% - Group1_V1_Grating_tuning_SEM-or-SD.png and .fig
% - Group1_V1_Plaid_tuning_SEM-or-SD.png and .fig
% - Group1_V1_DI_OSI_distribution.png and .fig
% - Group1_V1_Pattern_component_analysis.png and .fig
% - Baseline-subtracted tuning filenames additionally contain _sponsub.
% - OSI-selected tuning filenames additionally contain OSI_<min>_to_<max>.
%
% One MAT is saved per probe/kilosort folder. All mapped model groups on that
% probe are stored in gpl_results.group. Use gpl_results.group_indices and
% each entry's model_group_index to preserve the original model-group order.
%
% Notes:
% 1. Spontaneous subtraction is optional. The baseline file is selected by
%    stim_tag, analysis_window, and bin_size through baseline_data_index.mat.
% 2. raw_fr is unit x trial x bin. The trial response is the mean raw_fr
%    across bins, which is the average firing rate across the full window.
% 3. SD and SEM are always both saved. error_method only controls the
%    shaded error band in the tuning figures and the tuning filenames.
% 4. In spontaneous-subtracted mode, DI values above 1.6 are grouped into
%    one overflow bar labeled >1.6 in the distribution figure.
% 5. DI and OSI distribution panels show both mean and median.
% 6. Area names do not need to be globally unique. For example,
%       group_probes = [0, 0, 1]
%       group_names  = {'V1', 'V2', 'V1'}
%    is valid because model-group index and probe ID preserve the mapping.
% 7. The same probe/area pair may not appear twice because per-unit area
%    labels alone cannot distinguish two such populations.
% 8. Figure filenames contain both model-group index and area name. The MAT
%    filename remains unchanged and contains all groups for that probe.
% 9. MAT compatibility: existing result fields, nesting, unit order and
%    numerical calculations are unchanged. New save/OSI display options
%    are not added to gpl_results. Existing .files tuning paths follow the
%    actual raw/_sponsub figure names, even when saving is disabled.
% 10. ID means the 1-based neuron position within the target MODEL GROUP,
%     as in reconstruction_visualization_case_example, for the same target
%     run and retained unit population. It is NOT a Kilosort cluster ID or
%     the panel number. target_unit_index preserves gaps when GPL data are
%     missing for some target neurons. Depth sorting/OSI selection do not
%     renumber cells. With nan_trial_strategy == 6, this existing GPL analysis
%     selects the target raw_fr population; reconstruction IDs agree when
%     the reconstruction uses that same retained population.
% 11. Run GPL_tuning_case_neuron separately to select model-local IDs from
%     an existing result MAT and export one grating+plaid figure per cell.
% =========================================================================

clc;
clear;

%% ----------------------- User parameters -----------------------
root_folder = 'I:\MC_np_data';
runName = 'RafiL001p0094';
runind = 1;                         % run index after -g

% Explicit model-group mapping. Array position is the model-group index.
% The following example means:
%   model group 1 -> probe 0, V1
%   model group 2 -> probe 0, V2
%   model group 3 -> probe 1, V1
% This mapping is checked against target_run.group_probe and group_name.
group_probes = [0, 1];
group_names = {'V1', 'MT'};

% GPL run used for grating/plaid tuning and pattern/component analysis.
gpl_stim_tag = '[dir12_gpl_2_200isi]';

% Whether DI, OSI, and the component predictor use spontaneous/baseline
% firing rates. Tuning figures also follow this option: true uses the saved
% trial-wise baseline-subtracted mean AND its corresponding SD/SEM.
subtract_spontaneous = true;

% Requested baseline version. The program requires one unique index entry
% matching gpl_stim_tag, this window, and this bin size.
baseline_analysis_window = [-0.1 0];
baseline_bin_size = 0.1;
baseline_index_filename = 'baseline_data_index.mat';

% Separate run used only to define the neuron whitelist.
target_stim_tag = '[MC_200_3_200isi_frame_hsp]';

% Leave empty to use data_runs.mat in the shared CatGT folder.
dat_file = '';

% Error band shown in grating/plaid tuning figures.
% Options: 'SEM' or 'SD'. Both are saved for each group inside the MAT.
error_method = 'SD';

% Pattern/component classification threshold.
pattern_z_threshold = 1.28;

% Distribution binning and bar appearance.
selectivity_bin_edges = 0:0.1:1;
distribution_bar_width = 0.82;      % < 1 leaves a gap between bars

% Base output MAT filename. Only the optional _sponsub suffix is inserted.
% The same filename is used in different probe/kilosort folders:
%   unit_gpl_results.mat
%   unit_gpl_results_sponsub.mat
gpl_mat_name = 'unit_gpl_results.mat';

% Additional tuning grids selected by grating OSI, separately for each area.
% Both endpoints are INCLUDED. NaN/Inf OSI values are excluded. The same
% cells appear in grating and plaid, in the original depth-descending order.
plot_osi_selected_tuning = true;
osi_range = [0.3 0.7];

% Independent file-saving switches. Turning a switch off does not stop the
% corresponding calculation or figure creation. The MAT format stays the
% same as before; only whether it is written is controlled here.
save_mat = true;
save_grating_tuning_png = true;
save_grating_tuning_fig = false;
save_plaid_tuning_png = true;
save_plaid_tuning_fig = false;
save_selectivity_png = true;
save_selectivity_fig = false;
save_pattern_component_png = true;
save_pattern_component_fig = false;
save_osi_grating_tuning_png = true;
save_osi_grating_tuning_fig = false;
save_osi_plaid_tuning_png = true;
save_osi_plaid_tuning_fig = false;

% Figure visibility while the script runs: 'on' or 'off'.
figure_visibility = 'on';
% false leaves figures open, including when no files are saved.
% true closes each figure after processing its optional file exports.
close_after_save = false;

%% ----------------------- Validate user parameters -----------------------
group_names = normalize_text_list_local(group_names, 'group_names');
group_names = reshape(group_names, 1, []);
group_probes = double(group_probes(:)');

if isempty(group_names)
    error('group_names must contain at least one area name.');
end

if numel(group_probes) ~= numel(group_names)
    error('group_probes and group_names must have the same length.');
end

if any(~isfinite(group_probes)) || any(group_probes < 0) || ...
        any(group_probes ~= round(group_probes))
    error('group_probes must contain finite nonnegative integer probe IDs.');
end

for g = 1:numel(group_names)
    earlier_same_pair = group_probes(1:g-1) == group_probes(g) & ...
        strcmp(group_names(1:g-1), group_names{g});
    if any(earlier_same_pair)
        error(['The same probe/area pair appears more than once: probe %d, ', ...
            'area %s. Per-unit area labels cannot distinguish these groups.'], ...
            group_probes(g), group_names{g});
    end
end

error_method = upper(char(error_method));
if ~any(strcmp(error_method, {'SEM', 'SD'}))
    error('error_method must be ''SEM'' or ''SD''.');
end

if ~isscalar(pattern_z_threshold) || ...
        ~isnumeric(pattern_z_threshold) || ...
        ~isfinite(pattern_z_threshold) || ...
        pattern_z_threshold <= 0
    error('pattern_z_threshold must be a positive finite scalar.');
end

if ~isscalar(distribution_bar_width) || ...
        ~isnumeric(distribution_bar_width) || ...
        ~isfinite(distribution_bar_width) || ...
        distribution_bar_width <= 0 || distribution_bar_width >= 1
    error('distribution_bar_width must be a finite scalar in (0, 1).');
end

if ~islogical(subtract_spontaneous) || ~isscalar(subtract_spontaneous)
    error('subtract_spontaneous must be one logical scalar.');
end

if subtract_spontaneous
    baseline_analysis_window = double(baseline_analysis_window(:)');
    baseline_bin_size = double(baseline_bin_size);

    if numel(baseline_analysis_window) ~= 2 || ...
            any(~isfinite(baseline_analysis_window)) || ...
            baseline_analysis_window(2) <= baseline_analysis_window(1)
        error(['baseline_analysis_window must be [start end] with two ' ...
            'finite values and end > start.']);
    end

    if baseline_analysis_window(2) > 0
        error('baseline_analysis_window must end at or before time zero.');
    end

    if ~isscalar(baseline_bin_size) || ...
            ~isfinite(baseline_bin_size) || baseline_bin_size <= 0
        error('baseline_bin_size must be a positive finite scalar.');
    end

    if isempty(baseline_index_filename)
        error('baseline_index_filename cannot be empty.');
    end
end

if ~any(strcmp(lower(char(figure_visibility)), {'on', 'off'}))
    error('figure_visibility must be ''on'' or ''off''.');
end

logical_option_names = { ...
    'plot_osi_selected_tuning', 'save_mat', ...
    'save_grating_tuning_png', 'save_grating_tuning_fig', ...
    'save_plaid_tuning_png', 'save_plaid_tuning_fig', ...
    'save_selectivity_png', 'save_selectivity_fig', ...
    'save_pattern_component_png', 'save_pattern_component_fig', ...
    'save_osi_grating_tuning_png', 'save_osi_grating_tuning_fig', ...
    'save_osi_plaid_tuning_png', 'save_osi_plaid_tuning_fig', ...
    'close_after_save'};
logical_option_values = { ...
    plot_osi_selected_tuning, save_mat, ...
    save_grating_tuning_png, save_grating_tuning_fig, ...
    save_plaid_tuning_png, save_plaid_tuning_fig, ...
    save_selectivity_png, save_selectivity_fig, ...
    save_pattern_component_png, save_pattern_component_fig, ...
    save_osi_grating_tuning_png, save_osi_grating_tuning_fig, ...
    save_osi_plaid_tuning_png, save_osi_plaid_tuning_fig, ...
    close_after_save};
for option_idx = 1:numel(logical_option_names)
    option_value = logical_option_values{option_idx};
    if ~islogical(option_value) || ~isscalar(option_value)
        error('%s must be one logical scalar (true or false).', ...
            logical_option_names{option_idx});
    end
end

if ~isnumeric(osi_range) || ~isreal(osi_range) || numel(osi_range) ~= 2 || ...
        any(~isfinite(osi_range(:))) || osi_range(1) > osi_range(2)
    error('osi_range must be [minimum maximum], finite with minimum <= maximum.');
end
osi_range = double(osi_range(:)');

%% ----------------------- Build shared session paths -----------------------
run_g = sprintf('%s_g%d', runName, runind);
destDir = fullfile(root_folder, run_g);
cat_folder = fullfile(destDir, ['catgt_' run_g]);

if isempty(dat_file)
    dat_file = fullfile(cat_folder, 'data_runs.mat');
end

fprintf('destDir        : %s\n', destDir);
fprintf('cat_folder     : %s\n', cat_folder);
fprintf('GPL stim tag   : %s\n', gpl_stim_tag);
fprintf('Target stim tag: %s\n', target_stim_tag);
fprintf('Model data file: %s\n', dat_file);
fprintf('Requested model groups:\n');
for g = 1:numel(group_names)
    fprintf('  Group %d -> probe %d -> %s\n', ...
        g, group_probes(g), group_names{g});
end
fprintf('Error method   : %s\n', error_method);
fprintf('Spon subtract  : %d\n', subtract_spontaneous);

if subtract_spontaneous
    fprintf('Baseline window: [%g %g] s\n', ...
        baseline_analysis_window(1), baseline_analysis_window(2));
    fprintf('Baseline bin   : %g s\n', baseline_bin_size);
end

%% ----------------------- Load target-selected unit IDs -----------------------
if ~isfile(dat_file)
    error('Missing model data file: %s', dat_file);
end

M = load(dat_file, 'data_runs');
if ~isfield(M, 'data_runs')
    error('data_runs not found in %s', dat_file);
end

data_runs = M.data_runs;
target_run_idx = find_cell_run_by_stim_tag( ...
    data_runs, target_stim_tag, 'data_runs');
target_run = data_runs{target_run_idx};

group_selections = resolve_target_group_selections_local( ...
    target_run, group_probes, group_names);

%% ----------------------- Process each requested probe -----------------------
probes_to_process = unique(group_probes, 'stable');

if subtract_spontaneous
    output_suffix = '_sponsub';
else
    output_suffix = '';
end

output_mat_name = append_suffix_before_extension( ...
    gpl_mat_name, output_suffix);

for probe_list_idx = 1:numel(probes_to_process)

    thisProbe = probes_to_process(probe_list_idx);
    this_group_indices = find(group_probes == thisProbe);
    imecStr = sprintf('imec%d', thisProbe);
    probe_folder = fullfile(cat_folder, [run_g '_' imecStr]);

    fprintf('\n============================================================\n');
    fprintf('Processing probe %d, model groups %s\n', ...
        thisProbe, mat2str(this_group_indices));
    fprintf('probe_folder: %s\n', probe_folder);
    fprintf('============================================================\n');

    if ~isfolder(probe_folder)
        warning('probe_folder does not exist, skipping probe %d: %s', ...
            thisProbe, probe_folder);
        continue;
    end

    for local_group_idx = 1:numel(this_group_indices)
        model_group_index = this_group_indices(local_group_idx);
        selection = group_selections(model_group_index);
        fprintf(['  Group %d -> %s | unit-ID field %s | ', ...
            'unit-area field %s | units %d\n'], ...
            model_group_index, selection.group_name, ...
            selection.target_unit_id_field, ...
            selection.target_unit_groupname_field, ...
            numel(selection.target_unit_ids));
    end

    %% ----------------------- Find kilosort folders -----------------------
    d = dir(fullfile(probe_folder, 'kilosort*'));
    d = d([d.isdir]);

    if isempty(d)
        warning('No kilosort* folders found under probe %d: %s', ...
            thisProbe, probe_folder);
        continue;
    end

    [~, idx] = sort(lower({d.name}));
    d = d(idx);

    fprintf('Found %d kilosort folder(s) under probe %d.\n', ...
        numel(d), thisProbe);

    %% ----------------------- Process each kilosort folder -----------------------
    for i = 1:numel(d)

        ksDir = fullfile(d(i).folder, d(i).name);
        fprintf('\nProcessing probe %d, ksDir: %s\n', thisProbe, ksDir);

        try
            bined_file = fullfile(ksDir, 'bined_data_allruns.mat');
            if ~isfile(bined_file)
                error('Missing file: %s', bined_file);
            end

            S = load(bined_file, 'bined_data_allruns');
            if ~isfield(S, 'bined_data_allruns')
                error('bined_data_allruns not found in %s', bined_file);
            end

            bined_data_allruns = S.bined_data_allruns;
            gpl_run_idx = find_cell_run_by_stim_tag( ...
                bined_data_allruns, gpl_stim_tag, 'bined_data_allruns');
            gpl_data = bined_data_allruns{gpl_run_idx};

            %% ----------------------- Load requested baseline version -----------------------
            if subtract_spontaneous
                [baseline_data, baseline_source] = ...
                    load_matching_baseline_data( ...
                    ksDir, ...
                    baseline_index_filename, ...
                    gpl_stim_tag, ...
                    baseline_analysis_window, ...
                    baseline_bin_size);
            else
                baseline_data = [];
                baseline_source = struct();
            end

            %% ----------------------- Compute every group on this probe -----------------------
            group_results = struct([]);

            for local_group_idx = 1:numel(this_group_indices)
                model_group_index = this_group_indices(local_group_idx);
                selection = group_selections(model_group_index);

                fprintf('  Computing Group %d -> probe %d -> %s\n', ...
                    model_group_index, thisProbe, selection.group_name);

                this_result = compute_gpl_results( ...
                    gpl_data, ...
                    selection.target_unit_ids, ...
                    selection.target_unit_id_field, ...
                    selection.target_unit_groupname_field, ...
                    selection.target_groupd_field, ...
                    model_group_index, ...
                    selection.target_expected_unit_count, ...
                    thisProbe, ...
                    selection.group_name, ...
                    selection.area_file_tag, ...
                    selection.group_file_tag, ...
                    ksDir, ...
                    dat_file, ...
                    target_run_idx, ...
                    gpl_run_idx, ...
                    gpl_stim_tag, ...
                    target_stim_tag, ...
                    error_method, ...
                    pattern_z_threshold, ...
                    distribution_bar_width, ...
                    subtract_spontaneous, ...
                    baseline_data, ...
                    baseline_source);

                % Preserve raw-mode names; distinguish baseline-subtracted
                % tuning with the same _sponsub suffix used by the analysis.
                base_grating = sprintf('%s_Grating_tuning_%s%s', ...
                    selection.group_file_tag, error_method, output_suffix);
                base_plaid = sprintf('%s_Plaid_tuning_%s%s', ...
                    selection.group_file_tag, error_method, output_suffix);

                % Selectivity and pattern/component results change with
                % baseline subtraction, so these names receive _sponsub.
                base_selectivity = sprintf('%s_DI_OSI_distribution%s', ...
                    selection.group_file_tag, output_suffix);
                base_pattern = sprintf( ...
                    '%s_Pattern_component_analysis%s', ...
                    selection.group_file_tag, output_suffix);

                this_result.output_suffix = output_suffix;
                this_result.files = struct();
                this_result.files.mat = fullfile(ksDir, output_mat_name);
                this_result.files.grating_png = fullfile(ksDir, ...
                    [base_grating '.png']);
                this_result.files.grating_fig = fullfile(ksDir, ...
                    [base_grating '.fig']);
                this_result.files.plaid_png = fullfile(ksDir, ...
                    [base_plaid '.png']);
                this_result.files.plaid_fig = fullfile(ksDir, ...
                    [base_plaid '.fig']);
                this_result.files.selectivity_png = fullfile(ksDir, ...
                    [base_selectivity '.png']);
                this_result.files.selectivity_fig = fullfile(ksDir, ...
                    [base_selectivity '.fig']);
                this_result.files.pattern_component_png = fullfile(ksDir, ...
                    [base_pattern '.png']);
                this_result.files.pattern_component_fig = fullfile(ksDir, ...
                    [base_pattern '.fig']);

                if isempty(group_results)
                    group_results = this_result;
                else
                    group_results(end + 1) = this_result; %#ok<SAGROW>
                end
            end

            %% ----------------------- Build one probe-level MAT structure -----------------------
            gpl_results = struct();
            gpl_results.format_version = 'grouped_by_probe_v1';
            gpl_results.probe_id = thisProbe;
            gpl_results.ksDir = ksDir;
            gpl_results.gpl_stim_tag = gpl_stim_tag;
            gpl_results.target_stim_tag = target_stim_tag;
            gpl_results.model_data_file = dat_file;
            gpl_results.target_run_index = target_run_idx;
            gpl_results.gpl_run_index = gpl_run_idx;
            gpl_results.baseline_subtracted = ...
                logical(subtract_spontaneous);
            gpl_results.output_suffix = output_suffix;
            gpl_results.group_indices = this_group_indices(:)';
            gpl_results.group_probes = ...
                group_probes(this_group_indices);
            gpl_results.group_names = group_names(this_group_indices);
            gpl_results.model_group_indices = 1:numel(group_names);
            gpl_results.model_group_probes = group_probes;
            gpl_results.model_group_names = group_names;
            gpl_results.num_groups_in_file = numel(group_results);
            gpl_results.num_model_groups = numel(group_names);
            gpl_results.group = group_results;
            gpl_results.analysis_window = group_results(1).analysis_window;
            gpl_results.bin_size = group_results(1).bin_size;
            gpl_results.pattern_z_threshold = pattern_z_threshold;
            gpl_results.plaid_component_separation_deg = ...
                group_results(1).plaid_component_separation_deg;
            gpl_results.error_method_for_plot = error_method;
            gpl_results.files = struct();
            gpl_results.files.mat = fullfile(ksDir, output_mat_name);

            % Save once before plotting so all numerical results remain
            % available even if a later figure export fails.
            if save_mat
                save(gpl_results.files.mat, 'gpl_results');
            end

            %% ----------------------- Plot every group on this probe -----------------------
            for local_group_idx = 1:numel(group_results)
                this_result = group_results(local_group_idx);
                model_group_index = this_result.model_group_index;
                group_name = this_result.group_name;
                group_display_name = sprintf( ...
                    'Group %d: %s', model_group_index, group_name);

                model_local_ids = get_model_local_ids_for_plot_local(this_result);
                grating_panel_labels = make_tuning_panel_labels_local( ...
                    model_local_ids, this_result.grating.DI, ...
                    this_result.grating.OSI, this_result.plaid.PI, 'grating');
                plaid_panel_labels = make_tuning_panel_labels_local( ...
                    model_local_ids, this_result.grating.DI, ...
                    this_result.grating.OSI, this_result.plaid.PI, 'plaid');
                [grating_mean_for_plot, grating_error_for_plot] = ...
                    get_tuning_display_local(this_result.grating, ...
                    error_method, subtract_spontaneous);
                [plaid_mean_for_plot, plaid_error_for_plot] = ...
                    get_tuning_display_local(this_result.plaid, ...
                    error_method, subtract_spontaneous);
                if subtract_spontaneous
                    tuning_state_label = ', baseline subtracted';
                else
                    tuning_state_label = '';
                end

                fig = plot_direction_tuning( ...
                    this_result.grating.directions, ...
                    grating_mean_for_plot, grating_error_for_plot, ...
                    this_result.plot.depth_desc_order, ...
                    sprintf('%s grating tuning (%s%s)', ...
                    group_display_name, error_method, tuning_state_label), ...
                    figure_visibility, grating_panel_labels);
                save_figure_pair(fig, ...
                    this_result.files.grating_png, ...
                    this_result.files.grating_fig, ...
                    save_grating_tuning_png, save_grating_tuning_fig, ...
                    close_after_save);

                fig = plot_direction_tuning( ...
                    this_result.plaid.directions, ...
                    plaid_mean_for_plot, plaid_error_for_plot, ...
                    this_result.plot.depth_desc_order, ...
                    sprintf('%s plaid tuning (%s%s)', ...
                    group_display_name, error_method, tuning_state_label), ...
                    figure_visibility, plaid_panel_labels);
                save_figure_pair(fig, ...
                    this_result.files.plaid_png, ...
                    this_result.files.plaid_fig, ...
                    save_plaid_tuning_png, save_plaid_tuning_fig, ...
                    close_after_save);

                % OSI selection only affects the display. Do not filter or
                % renumber the numerical results stored in gpl_results.
                if plot_osi_selected_tuning
                    osi_values = this_result.grating.OSI(:);
                    osi_keep = isfinite(osi_values) & ...
                        osi_values >= osi_range(1) & ...
                        osi_values <= osi_range(2);
                    depth_order = this_result.plot.depth_desc_order(:);
                    osi_plot_order = depth_order(osi_keep(depth_order));

                    fprintf('  Group %d (%s): OSI in [%g, %g], %d/%d cells.\n', ...
                        model_group_index, group_name, osi_range(1), ...
                        osi_range(2), numel(osi_plot_order), numel(osi_values));

                    if ~isempty(osi_plot_order)
                        osi_file_tag = make_osi_range_tag_local(osi_range);
                        osi_title = sprintf('OSI in [%g, %g], n = %d', ...
                            osi_range(1), osi_range(2), numel(osi_plot_order));
                        base_osi_grating = sprintf( ...
                            '%s_Grating_tuning_%s_OSI_%s%s', ...
                            this_result.group_file_tag, error_method, ...
                            osi_file_tag, output_suffix);
                        base_osi_plaid = sprintf( ...
                            '%s_Plaid_tuning_%s_OSI_%s%s', ...
                            this_result.group_file_tag, error_method, ...
                            osi_file_tag, output_suffix);

                        fig = plot_direction_tuning( ...
                            this_result.grating.directions, ...
                            grating_mean_for_plot, grating_error_for_plot, ...
                            osi_plot_order, ...
                            sprintf('%s grating tuning (%s%s), %s', ...
                            group_display_name, error_method, ...
                            tuning_state_label, osi_title), ...
                            figure_visibility, grating_panel_labels);
                        save_figure_pair(fig, ...
                            fullfile(ksDir, [base_osi_grating '.png']), ...
                            fullfile(ksDir, [base_osi_grating '.fig']), ...
                            save_osi_grating_tuning_png, ...
                            save_osi_grating_tuning_fig, close_after_save);

                        fig = plot_direction_tuning( ...
                            this_result.plaid.directions, ...
                            plaid_mean_for_plot, plaid_error_for_plot, ...
                            osi_plot_order, ...
                            sprintf('%s plaid tuning (%s%s), %s', ...
                            group_display_name, error_method, ...
                            tuning_state_label, osi_title), ...
                            figure_visibility, plaid_panel_labels);
                        save_figure_pair(fig, ...
                            fullfile(ksDir, [base_osi_plaid '.png']), ...
                            fullfile(ksDir, [base_osi_plaid '.fig']), ...
                            save_osi_plaid_tuning_png, ...
                            save_osi_plaid_tuning_fig, close_after_save);
                    else
                        fprintf('  No cells in this OSI range; no selected tuning grids.\n');
                    end
                end

                fig = plot_di_osi_distributions( ...
                    this_result.grating.DI, ...
                    this_result.grating.OSI, ...
                    selectivity_bin_edges, ...
                    distribution_bar_width, ...
                    group_display_name, ...
                    figure_visibility, ...
                    subtract_spontaneous);
                save_figure_pair(fig, ...
                    this_result.files.selectivity_png, ...
                    this_result.files.selectivity_fig, ...
                    save_selectivity_png, save_selectivity_fig, ...
                    close_after_save);

                fig = plot_pattern_component_analysis( ...
                    this_result.plaid.Zp, ...
                    this_result.plaid.Zc, ...
                    this_result.plaid.PI, ...
                    this_result.plaid.is_pattern, ...
                    this_result.plaid.is_component, ...
                    this_result.plaid.is_unclassified, ...
                    pattern_z_threshold, ...
                    distribution_bar_width, ...
                    group_display_name, ...
                    figure_visibility);
                save_figure_pair(fig, ...
                    this_result.files.pattern_component_png, ...
                    this_result.files.pattern_component_fig, ...
                    save_pattern_component_png, save_pattern_component_fig, ...
                    close_after_save);

                fprintf('  Finished Group %d (%s) figures.\n', ...
                    model_group_index, group_name);
            end

            % Retain the original MAT content and save timing when enabled.
            if save_mat
                save(gpl_results.files.mat, 'gpl_results');
                fprintf('Saved probe-level GPL MAT:\n  %s\n', ...
                    gpl_results.files.mat);
            else
                fprintf('MAT saving disabled for probe %d: %s\n', thisProbe, ksDir);
            end

        catch ME
            fprintf(2, 'Error for probe %d, ksDir %s\n', ...
                thisProbe, ksDir);
            fprintf(2, '%s\n', getReport(ME, 'extended', ...
                'hyperlinks', 'off'));
        end
    end
end

fprintf('\nDone.\n');

%% ======================= Local functions =======================

function run_idx = find_cell_run_by_stim_tag(cell_of_structs, stim_tag, source_name)
% Find exactly one cell entry whose .stim_tag matches stim_tag.

    if ~iscell(cell_of_structs)
        error('%s must be a cell array.', source_name);
    end

    run_idx = [];
    for r = 1:numel(cell_of_structs)
        entry = cell_of_structs{r};
        if isempty(entry) || ~isstruct(entry) || ~isfield(entry, 'stim_tag')
            continue;
        end
        if strcmp(entry.stim_tag, stim_tag)
            run_idx(end+1) = r; %#ok<AGROW>
        end
    end

    if isempty(run_idx)
        error('stim_tag not found in %s: %s', source_name, stim_tag);
    end
    if numel(run_idx) > 1
        error('Duplicate stim_tag found in %s: %s', source_name, stim_tag);
    end
end

function selections = resolve_target_group_selections_local( ...
        target_run, requested_group_probes, requested_group_names)
% Validate the explicit group/probe/area mapping, then select each model
% group's target-run unit IDs. Model-group index is the array position.

% Group-level mapping:
%   target_run.group_name
%   target_run.group_probe
%
% Per-unit mapping, normal strategies:
%   probeN_usedunit_ids
%   probeN_usedunit_groupname
%
% Per-unit mapping, nan_trial_strategy == 6:
%   raw_fr_probeN_usedunit_ids
%   raw_fr_probeN_usedunit_groupname

    required_fields = {'group_name', 'group_probe'};
    for k = 1:numel(required_fields)
        if ~isfield(target_run, required_fields{k})
            error('Target run is missing field %s.', required_fields{k});
        end
    end

    model_group_names = normalize_text_list_local( ...
        target_run.group_name, 'target_run.group_name');
    model_group_names = reshape(model_group_names, 1, []);
    model_group_probes = double(target_run.group_probe(:)');

    if isempty(model_group_names) || ...
            numel(model_group_names) ~= numel(model_group_probes)
        error(['target_run.group_name and target_run.group_probe must have ', ...
            'the same nonzero length.']);
    end

    if any(~isfinite(model_group_probes)) || ...
            any(model_group_probes < 0) || ...
            any(model_group_probes ~= round(model_group_probes))
        error('target_run.group_probe must contain finite 0-based integers.');
    end

    requested_group_names = normalize_text_list_local( ...
        requested_group_names, 'requested_group_names');
    requested_group_names = reshape(requested_group_names, 1, []);
    requested_group_probes = double(requested_group_probes(:)');

    if numel(requested_group_names) ~= numel(model_group_names) || ...
            numel(requested_group_probes) ~= numel(model_group_probes)
        error(['The explicit mapping contains %d groups, but target_run ', ...
            'contains %d model groups. group_probes and group_names must ', ...
            'describe every model group in its original order.'], ...
            numel(requested_group_names), numel(model_group_names));
    end

    for g = 1:numel(model_group_names)
        if requested_group_probes(g) ~= model_group_probes(g)
            error(['Mapping mismatch for model group %d: group_probes(%d) ', ...
                'is %d, but target_run.group_probe(%d) is %d.'], ...
                g, g, requested_group_probes(g), g, model_group_probes(g));
        end
        if ~strcmp(requested_group_names{g}, model_group_names{g})
            error(['Mapping mismatch for model group %d: group_names{%d} ', ...
                'is %s, but target_run.group_name{%d} is %s.'], ...
                g, g, requested_group_names{g}, g, model_group_names{g});
        end
    end

    empty_selection = struct( ...
        'group_name', '', ...
        'area_name', '', ...
        'area_file_tag', '', ...
        'group_file_tag', '', ...
        'model_group_index', [], ...
        'probe_id', [], ...
        'target_unit_ids', [], ...
        'target_unit_id_field', '', ...
        'target_unit_groupname_field', '', ...
        'target_groupd_field', '', ...
        'target_expected_unit_count', []);

    selections = repmat(empty_selection, 1, numel(model_group_names));

    for model_group_index = 1:numel(model_group_names)
        area_name = requested_group_names{model_group_index};
        probe_id = requested_group_probes(model_group_index);

        same_probe_area = model_group_probes == probe_id & ...
            strcmp(model_group_names, area_name);
        if sum(same_probe_area) ~= 1
            error(['Probe %d and area %s identify %d model groups. This ', ...
                'program requires each probe/area pair to identify exactly ', ...
                'one model group.'], ...
                probe_id, area_name, sum(same_probe_area));
        end

        [probe_unit_ids, probe_unit_area_names, id_field, ...
            groupname_field, use_rawfr_metadata] = ...
            get_target_probe_unit_metadata_local(target_run, probe_id);

        [target_groupd, target_groupd_field] = ...
            get_target_groupd_local(target_run, use_rawfr_metadata);

        if numel(target_groupd) ~= numel(model_group_names)
            error(['%s has %d entries, but target_run.group_name has %d ', ...
                'entries.'], target_groupd_field, numel(target_groupd), ...
                numel(model_group_names));
        end

        expected_unit_count = target_groupd(model_group_index);
        take_area = strcmp(probe_unit_area_names, area_name);
        selected_unit_ids = probe_unit_ids(take_area);

        if isempty(selected_unit_ids)
            error(['No target-selected units for area %s were found in %s ', ...
                'for probe %d.'], area_name, groupname_field, probe_id);
        end

        if numel(selected_unit_ids) ~= expected_unit_count
            error(['Area-unit count mismatch for area %s, model group %d, ', ...
                'probe %d: %s reports %d units, but filtering %s by area ', ...
                'name found %d unit IDs.'], ...
                area_name, model_group_index, probe_id, ...
                target_groupd_field, expected_unit_count, ...
                groupname_field, numel(selected_unit_ids));
        end

        if any(~isfinite(selected_unit_ids))
            error('Target-selected unit IDs for area %s contain nonfinite values.', ...
                area_name);
        end

        if numel(unique(selected_unit_ids)) ~= numel(selected_unit_ids)
            error('Target-selected unit IDs for area %s contain duplicates.', ...
                area_name);
        end

        area_file_tag = make_filename_safe_local(area_name);

        group_file_tag = sprintf('Group%d_%s', ...
            model_group_index, area_file_tag);

        selections(model_group_index).group_name = area_name;
        selections(model_group_index).area_name = area_name;
        selections(model_group_index).area_file_tag = area_file_tag;
        selections(model_group_index).group_file_tag = group_file_tag;
        selections(model_group_index).model_group_index = model_group_index;
        selections(model_group_index).probe_id = probe_id;
        selections(model_group_index).target_unit_ids = selected_unit_ids(:);
        selections(model_group_index).target_unit_id_field = id_field;
        selections(model_group_index).target_unit_groupname_field = ...
            groupname_field;
        selections(model_group_index).target_groupd_field = ...
            target_groupd_field;
        selections(model_group_index).target_expected_unit_count = ...
            expected_unit_count;
    end
end

function [unit_ids, unit_area_names, id_field, groupname_field, ...
        use_rawfr_metadata] = ...
        get_target_probe_unit_metadata_local(target_run, probe_id)
% Read matched unit-ID and per-unit area-name fields for one probe.

    standard_id_field = sprintf('probe%d_usedunit_ids', probe_id);
    standard_groupname_field = ...
        sprintf('probe%d_usedunit_groupname', probe_id);
    rawfr_id_field = sprintf('raw_fr_probe%d_usedunit_ids', probe_id);
    rawfr_groupname_field = ...
        sprintf('raw_fr_probe%d_usedunit_groupname', probe_id);

    has_standard_id = isfield(target_run, standard_id_field);
    has_standard_groupname = isfield(target_run, standard_groupname_field);
    has_rawfr_id = isfield(target_run, rawfr_id_field);
    has_rawfr_groupname = isfield(target_run, rawfr_groupname_field);

    if xor(has_standard_id, has_standard_groupname)
        error(['Target run contains only one of the paired fields %s and %s.'], ...
            standard_id_field, standard_groupname_field);
    end

    if xor(has_rawfr_id, has_rawfr_groupname)
        error(['Target run contains only one of the paired fields %s and %s.'], ...
            rawfr_id_field, rawfr_groupname_field);
    end

    strategy_six = isfield(target_run, 'nan_trial_strategy') && ...
        isequal(double(target_run.nan_trial_strategy), 6);

    if strategy_six
        if ~(has_rawfr_id && has_rawfr_groupname)
            error(['nan_trial_strategy == 6 requires %s and %s for this ', ...
                'raw-fr GPL analysis.'], rawfr_id_field, rawfr_groupname_field);
        end
        id_field = rawfr_id_field;
        groupname_field = rawfr_groupname_field;
        use_rawfr_metadata = true;
    elseif has_standard_id && has_standard_groupname
        id_field = standard_id_field;
        groupname_field = standard_groupname_field;
        use_rawfr_metadata = false;
    elseif has_rawfr_id && has_rawfr_groupname
        id_field = rawfr_id_field;
        groupname_field = rawfr_groupname_field;
        use_rawfr_metadata = true;
    else
        error(['Target run contains neither a complete standard nor a ', ...
            'complete raw_fr unit-metadata pair for probe %d.'], probe_id);
    end

    unit_ids = double(target_run.(id_field));
    unit_ids = unit_ids(:);
    unit_area_names = normalize_text_list_local( ...
        target_run.(groupname_field), ...
        ['target_run.' groupname_field]);
    unit_area_names = unit_area_names(:);

    if isempty(unit_ids)
        error('Target-selected unit list is empty in field %s.', id_field);
    end

    if numel(unit_area_names) ~= numel(unit_ids)
        error(['%s contains %d IDs, but %s contains %d area names.'], ...
            id_field, numel(unit_ids), groupname_field, ...
            numel(unit_area_names));
    end

    if any(~isfinite(unit_ids))
        error('Target-selected unit IDs in %s contain nonfinite values.', ...
            id_field);
    end

    if numel(unique(unit_ids)) ~= numel(unit_ids)
        error('Target-selected unit IDs in %s contain duplicates.', id_field);
    end
end

function [groupd, field_name] = ...
        get_target_groupd_local(target_run, use_rawfr_metadata)
% Read the group sizes corresponding to the selected unit-metadata version.

    if use_rawfr_metadata
        field_name = 'raw_fr_groupd';
    else
        field_name = 'groupd';
    end

    if ~isfield(target_run, field_name)
        error('Target run is missing field %s.', field_name);
    end

    groupd = double(target_run.(field_name));
    groupd = groupd(:)';

    if isempty(groupd) || any(~isfinite(groupd)) || ...
            any(groupd <= 0) || any(groupd ~= round(groupd))
        error('%s must contain positive finite integer group sizes.', ...
            field_name);
    end
end

function names = normalize_text_list_local(raw_names, parameter_name)
% Normalize text input to a cell array of nonempty character vectors.

    if isstring(raw_names)
        names = cellstr(raw_names(:));
    elseif ischar(raw_names)
        if size(raw_names, 1) == 1
            names = {raw_names};
        else
            names = cellstr(raw_names);
        end
    elseif iscategorical(raw_names)
        names = cellstr(string(raw_names(:)));
    elseif iscell(raw_names)
        names = raw_names(:);
    else
        error('%s must be text or a cell array of text.', parameter_name);
    end

    for k = 1:numel(names)
        value = names{k};
        if isstring(value) && isscalar(value)
            value = char(value);
        end
        if ~ischar(value)
            error('%s{%d} must be a character vector or string scalar.', ...
                parameter_name, k);
        end
        value = strtrim(value);
        if isempty(value)
            error('%s{%d} cannot be empty.', parameter_name, k);
        end
        names{k} = value;
    end
end

function safe_name = make_filename_safe_local(value)
% Convert one area name to a portable filename component.

    value = char(string(value));
    value = strtrim(value);
    safe_name = regexprep(value, '[^A-Za-z0-9_-]+', '_');
    safe_name = regexprep(safe_name, '_+', '_');
    safe_name = regexprep(safe_name, '^_+|_+$', '');

    if isempty(safe_name)
        error('Area name %s does not contain a usable filename character.', ...
            value);
    end
end

function gpl_results = compute_gpl_results( ...
        gpl_data, target_unit_ids, target_unit_field, ...
        target_unit_groupname_field, target_groupd_field, ...
        model_group_index, target_expected_unit_count, ...
        probe_id, group_name, area_file_tag, group_file_tag, ...
        ksDir, dat_file, ...
        target_run_idx, gpl_run_idx, ...
        gpl_stim_tag, target_stim_tag, error_method, ...
        pattern_z_threshold, distribution_bar_width, ...
        subtract_spontaneous, baseline_data, baseline_source)
% Compute tuning, selectivity, and pattern/component metrics for one area.

    validate_gpl_bined_data(gpl_data);

    gpl_all_unit_ids = double(gpl_data.unit_ids(:));
    if numel(unique(gpl_all_unit_ids)) ~= numel(gpl_all_unit_ids)
        error('gpl_data.unit_ids contains duplicates.');
    end

    % Keep target units in target-list order, and map them to GPL data rows.
    [in_gpl, gpl_unit_index_all] = ismember(target_unit_ids, gpl_all_unit_ids);
    target_unit_index = find(in_gpl);
    gpl_unit_index = gpl_unit_index_all(in_gpl);
    used_unit_ids = target_unit_ids(in_gpl);
    missing_target_unit_ids = target_unit_ids(~in_gpl);

    if isempty(used_unit_ids)
        error(['No target-selected units for area %s, probe %d were found ', ...
            'in the GPL run of %s.'], group_name, probe_id, ksDir);
    end

    if ~isempty(missing_target_unit_ids)
        warning(['%d/%d target-selected units were not found in the GPL run ' ...
            'for area %s, probe %d. Example missing unit ID: %g'], ...
            numel(missing_target_unit_ids), numel(target_unit_ids), ...
            group_name, probe_id, missing_target_unit_ids(1));
    end

    raw_fr_all = double(gpl_data.raw_fr);
    nTrial = size(raw_fr_all, 2);

    [selected_raw_fr_bin, response_fr_trial] = ...
        select_and_average_raw_fr( ...
        raw_fr_all, gpl_unit_index, nTrial, 'GPL stimulus raw_fr');

    % Trial-wise stimulus identity reconstructed from conditions.
    [stim_name_trial, grating_dir_trial, plaid_dir_trial, ...
        dir1_trial, dir2_trial] = get_gpl_trial_information( ...
        gpl_data.conditions, ...
        gpl_data.condition_index_per_trial, ...
        nTrial);

    is_grating = strcmpi(stim_name_trial, 'grating');
    is_plaid = strcmpi(stim_name_trial, 'plaid');

    if ~any(is_grating)
        error('No grating trials found in GPL conditions.');
    end
    if ~any(is_plaid)
        error('No plaid trials found in GPL conditions.');
    end

    grating_directions = unique_angles_deg( ...
        grating_dir_trial(is_grating & isfinite(grating_dir_trial)));
    plaid_directions = unique_angles_deg( ...
        plaid_dir_trial(is_plaid & isfinite(plaid_dir_trial)));

    if isempty(grating_directions)
        error('No finite grating directions were found.');
    end
    if isempty(plaid_directions)
        error('No finite plaid directions were found.');
    end

    % Detect one common component separation from plaid dir1/dir2.
    % The calculation is invariant to swapping dir1 and dir2.
    [plaid_component_separation_deg, ...
        plaid_component_separation_per_trial] = ...
        detect_plaid_component_separation( ...
        dir1_trial, dir2_trial, is_plaid);

    % Raw stimulus-period tuning curves.
    [g_mean, g_sd, g_sem, g_n_trials, g_n_valid_trials] = ...
        compute_direction_tuning( ...
        response_fr_trial, grating_dir_trial, is_grating, ...
        grating_directions);

    [p_mean, p_sd, p_sem, p_n_trials, p_n_valid_trials] = ...
        compute_direction_tuning( ...
        response_fr_trial, plaid_dir_trial, is_plaid, ...
        plaid_directions);

    % Optional baseline alignment and baseline-subtracted trial responses.
    if subtract_spontaneous
        baseline = prepare_baseline_for_gpl( ...
            baseline_data, baseline_source, gpl_data, used_unit_ids, ...
            stim_name_trial, grating_dir_trial, plaid_dir_trial, ...
            dir1_trial, dir2_trial, nTrial);

        baseline_fr_trial = baseline.response_fr_trial;
        response_fr_trial_sponsub = response_fr_trial - baseline_fr_trial;

        [g_baseline_mean, g_baseline_sd, g_baseline_sem, ...
            g_baseline_n_trials, g_baseline_n_valid_trials] = ...
            compute_direction_tuning( ...
            baseline_fr_trial, grating_dir_trial, is_grating, ...
            grating_directions);

        [p_baseline_mean, p_baseline_sd, p_baseline_sem, ...
            p_baseline_n_trials, p_baseline_n_valid_trials] = ...
            compute_direction_tuning( ...
            baseline_fr_trial, plaid_dir_trial, is_plaid, ...
            plaid_directions);

        [g_sponsub_mean, g_sponsub_sd, g_sponsub_sem, ...
            g_sponsub_n_trials, g_sponsub_n_valid_trials] = ...
            compute_direction_tuning( ...
            response_fr_trial_sponsub, ...
            grating_dir_trial, is_grating, grating_directions);

        [p_sponsub_mean, p_sponsub_sd, p_sponsub_sem, ...
            p_sponsub_n_trials, p_sponsub_n_valid_trials] = ...
            compute_direction_tuning( ...
            response_fr_trial_sponsub, ...
            plaid_dir_trial, is_plaid, plaid_directions);

        selectivity_mean_fr = g_sponsub_mean;
    else
        baseline = struct();
        baseline_fr_trial = [];
        response_fr_trial_sponsub = [];

        g_baseline_mean = [];
        g_baseline_sd = [];
        g_baseline_sem = [];
        g_baseline_n_trials = [];
        g_baseline_n_valid_trials = [];

        p_baseline_mean = [];
        p_baseline_sd = [];
        p_baseline_sem = [];
        p_baseline_n_trials = [];
        p_baseline_n_valid_trials = [];

        g_sponsub_mean = [];
        g_sponsub_sd = [];
        g_sponsub_sem = [];
        g_sponsub_n_trials = [];
        g_sponsub_n_valid_trials = [];

        p_sponsub_mean = [];
        p_sponsub_sd = [];
        p_sponsub_sem = [];
        p_sponsub_n_trials = [];
        p_sponsub_n_valid_trials = [];

        selectivity_mean_fr = g_mean;
    end

    % DI preferred direction and OSI are based on selectivity_mean_fr.
    % In spontaneous-subtracted mode this is G(theta)-B(theta).
    grating_selectivity = compute_grating_selectivity( ...
        selectivity_mean_fr, grating_directions, subtract_spontaneous);

    % D and P remain raw. Only C uses baseline when requested.
    plaid_analysis = compute_pattern_component_analysis( ...
        g_mean, grating_directions, ...
        p_mean, plaid_directions, ...
        plaid_component_separation_deg, ...
        pattern_z_threshold, ...
        subtract_spontaneous, ...
        g_baseline_mean);

    nUsed = numel(used_unit_ids);
    unit_depth_um_all = get_optional_unit_vector( ...
        gpl_data, 'unit_depth_um', numel(gpl_all_unit_ids));
    unit_channel_all = get_optional_unit_vector( ...
        gpl_data, 'unit_channel', numel(gpl_all_unit_ids));

    unit_depth_um = unit_depth_um_all(gpl_unit_index);
    unit_channel = unit_channel_all(gpl_unit_index);
    depth_desc_order = get_depth_desc_order(unit_depth_um, nUsed);

    % ----------------------- Pack output structure -----------------------
    gpl_results = struct();

    gpl_results.probe_id = probe_id;
    % group_name is retained for compatibility with existing downstream
    % programs. In this area-based version it is exactly the area name.
    gpl_results.group_name = group_name;
    gpl_results.area_name = group_name;
    gpl_results.area_file_tag = area_file_tag;
    gpl_results.group_file_tag = group_file_tag;
    gpl_results.model_group_index = model_group_index;
    gpl_results.ksDir = ksDir;

    gpl_results.gpl_stim_tag = gpl_stim_tag;
    gpl_results.target_stim_tag = target_stim_tag;
    gpl_results.model_data_file = dat_file;
    gpl_results.target_run_index = target_run_idx;
    gpl_results.gpl_run_index = gpl_run_idx;
    gpl_results.target_unit_id_field = target_unit_field;
    gpl_results.target_unit_groupname_field = ...
        target_unit_groupname_field;
    gpl_results.target_groupd_field = target_groupd_field;
    gpl_results.target_expected_unit_count = target_expected_unit_count;

    gpl_results.analysis_window = double(gpl_data.analysis_window);
    gpl_results.window_duration_s = ...
        double(gpl_data.analysis_window(2) - gpl_data.analysis_window(1));
    gpl_results.bin_size = double(gpl_data.bin_size);
    gpl_results.bin_edges = double(gpl_data.bin_edges);
    gpl_results.bin_centers = double(gpl_data.bin_centers);

    gpl_results.error_method_for_plot = error_method;
    gpl_results.plaid_component_separation_deg = ...
        plaid_component_separation_deg;
    gpl_results.pattern_z_threshold = pattern_z_threshold;
    gpl_results.baseline_subtracted = logical(subtract_spontaneous);

    % Unit identity and cross-run alignment.
    gpl_results.target_unit_ids = target_unit_ids(:);
    gpl_results.gpl_all_unit_ids = gpl_all_unit_ids(:);
    gpl_results.used_unit_ids = used_unit_ids(:);
    gpl_results.missing_target_unit_ids = missing_target_unit_ids(:);
    gpl_results.used_neuron_index = (1:nUsed)';
    gpl_results.target_unit_index = target_unit_index(:);
    gpl_results.gpl_unit_index = gpl_unit_index(:);
    gpl_results.unit_depth_um = unit_depth_um(:);
    gpl_results.unit_channel = unit_channel(:);

    % Trial-level stimulus-period data after target-unit filtering.
    gpl_results.raw_fr_bin = selected_raw_fr_bin;
    gpl_results.response_fr_trial = response_fr_trial;
    gpl_results.response_fr_trial_sponsub = response_fr_trial_sponsub;
    gpl_results.condition_index_per_trial = ...
        double(gpl_data.condition_index_per_trial(:));
    gpl_results.conditions = gpl_data.conditions;
    gpl_results.stim_name_trial = stim_name_trial;
    gpl_results.grating_dir_trial = grating_dir_trial;
    gpl_results.plaid_dir_trial = plaid_dir_trial;
    gpl_results.dir1_trial = dir1_trial;
    gpl_results.dir2_trial = dir2_trial;
    gpl_results.plaid_component_separation_per_trial = ...
        plaid_component_separation_per_trial;
    gpl_results.is_grating_trial = is_grating;
    gpl_results.is_plaid_trial = is_plaid;

    % Baseline source, alignment, and trial-level data.
    gpl_results.baseline = baseline;
    if subtract_spontaneous
        gpl_results.baseline.response_fr_trial = baseline_fr_trial;
    end

    % Grating results.
    gpl_results.grating = struct();
    gpl_results.grating.directions = grating_directions;
    gpl_results.grating.mean_fr = g_mean;
    gpl_results.grating.sd_fr = g_sd;
    gpl_results.grating.sem_fr = g_sem;
    gpl_results.grating.n_trials = g_n_trials;
    gpl_results.grating.n_valid_trials = g_n_valid_trials;

    gpl_results.grating.baseline_mean_fr = g_baseline_mean;
    gpl_results.grating.baseline_sd_fr = g_baseline_sd;
    gpl_results.grating.baseline_sem_fr = g_baseline_sem;
    gpl_results.grating.baseline_n_trials = g_baseline_n_trials;
    gpl_results.grating.baseline_n_valid_trials = ...
        g_baseline_n_valid_trials;

    gpl_results.grating.sponsub_mean_fr = g_sponsub_mean;
    gpl_results.grating.sponsub_sd_fr = g_sponsub_sd;
    gpl_results.grating.sponsub_sem_fr = g_sponsub_sem;
    gpl_results.grating.sponsub_n_trials = g_sponsub_n_trials;
    gpl_results.grating.sponsub_n_valid_trials = ...
        g_sponsub_n_valid_trials;
    gpl_results.grating.selectivity_input_mean_fr = selectivity_mean_fr;
    gpl_results.grating.selectivity_input_is_sponsub = ...
        logical(subtract_spontaneous);

    selectivity_fields = fieldnames(grating_selectivity);
    for k = 1:numel(selectivity_fields)
        f = selectivity_fields{k};
        gpl_results.grating.(f) = grating_selectivity.(f);
    end

    % Plaid results.
    gpl_results.plaid = struct();
    gpl_results.plaid.directions = plaid_directions;
    gpl_results.plaid.mean_fr = p_mean;
    gpl_results.plaid.sd_fr = p_sd;
    gpl_results.plaid.sem_fr = p_sem;
    gpl_results.plaid.n_trials = p_n_trials;
    gpl_results.plaid.n_valid_trials = p_n_valid_trials;

    gpl_results.plaid.baseline_mean_fr = p_baseline_mean;
    gpl_results.plaid.baseline_sd_fr = p_baseline_sd;
    gpl_results.plaid.baseline_sem_fr = p_baseline_sem;
    gpl_results.plaid.baseline_n_trials = p_baseline_n_trials;
    gpl_results.plaid.baseline_n_valid_trials = ...
        p_baseline_n_valid_trials;

    gpl_results.plaid.sponsub_mean_fr = p_sponsub_mean;
    gpl_results.plaid.sponsub_sd_fr = p_sponsub_sd;
    gpl_results.plaid.sponsub_sem_fr = p_sponsub_sem;
    gpl_results.plaid.sponsub_n_trials = p_sponsub_n_trials;
    gpl_results.plaid.sponsub_n_valid_trials = ...
        p_sponsub_n_valid_trials;

    plaid_fields = fieldnames(plaid_analysis);
    for k = 1:numel(plaid_fields)
        f = plaid_fields{k};
        gpl_results.plaid.(f) = plaid_analysis.(f);
    end

    gpl_results.plot = struct();
    gpl_results.plot.depth_desc_order = depth_desc_order(:);
    gpl_results.plot.distribution_bar_width = distribution_bar_width;
    gpl_results.plot.sponsub_DI_regular_max = 1.6;
end

function [baseline_data, source] = load_matching_baseline_data( ...
        ksDir, index_filename, stim_tag, requested_window, requested_bin_size)
% Select one baseline file by stim_tag, analysis_window, and bin_size.

    index_file = fullfile(ksDir, index_filename);
    if ~isfile(index_file)
        error('Missing baseline index file: %s', index_file);
    end

    S = load(index_file, 'baseline_data_index');
    if ~isfield(S, 'baseline_data_index') || ...
            ~isstruct(S.baseline_data_index)
        error(['baseline_data_index is missing or invalid in baseline ' ...
            'index file: %s'], index_file);
    end

    baseline_data_index = S.baseline_data_index;
    required_fields = {'stim_tag', 'analysis_window', 'bin_size', 'filename'};

    for f = 1:numel(required_fields)
        if ~isfield(baseline_data_index, required_fields{f})
            error('baseline_data_index is missing field %s in %s.', ...
                required_fields{f}, index_file);
        end
    end

    match = false(1, numel(baseline_data_index));

    for k = 1:numel(baseline_data_index)
        same_tag = strcmp( ...
            char(string(baseline_data_index(k).stim_tag)), stim_tag);

        same_window = same_numeric_vector_local( ...
            baseline_data_index(k).analysis_window, requested_window);

        same_bin = numeric_scalar_equal_local( ...
            baseline_data_index(k).bin_size, requested_bin_size);

        match(k) = same_tag && same_window && same_bin;
    end

    if ~any(match)
        error(['No baseline index entry matches the requested GPL baseline.\n' ...
            'stim_tag: %s\nanalysis_window: [%g %g]\nbin_size: %g\n' ...
            'Index file: %s'], ...
            stim_tag, requested_window(1), requested_window(2), ...
            requested_bin_size, index_file);
    end

    if sum(match) > 1
        error(['Multiple baseline index entries match stim_tag %s, window ' ...
            '[%g %g], and bin_size %g in %s.'], ...
            stim_tag, requested_window(1), requested_window(2), ...
            requested_bin_size, index_file);
    end

    entry_index = find(match, 1);
    entry = baseline_data_index(entry_index);
    stored_filename = char(string(entry.filename));

    if isfile(stored_filename)
        baseline_file = stored_filename;
    else
        baseline_file = fullfile(ksDir, stored_filename);
    end

    if ~isfile(baseline_file)
        error('Baseline data file referenced by the index is missing: %s', ...
            baseline_file);
    end

    B = load(baseline_file, 'baseline_data');
    if ~isfield(B, 'baseline_data') || ~isstruct(B.baseline_data)
        error('baseline_data is missing or invalid in %s.', baseline_file);
    end

    baseline_data = B.baseline_data;

    validate_loaded_baseline_identity( ...
        baseline_data, stim_tag, requested_window, requested_bin_size, ...
        baseline_file);

    source = struct();
    source.index_file = index_file;
    source.data_file = baseline_file;
    source.index_entry_number = entry_index;
    source.index_entry = entry;
    source.requested_stim_tag = stim_tag;
    source.requested_analysis_window = double(requested_window(:)');
    source.requested_bin_size = double(requested_bin_size);
end

function validate_loaded_baseline_identity( ...
        baseline_data, stim_tag, requested_window, requested_bin_size, ...
        baseline_file)
% Recheck the baseline file itself rather than trusting only the index.

    required_fields = {'stim_tag', 'analysis_window', 'bin_size'};

    for k = 1:numel(required_fields)
        if ~isfield(baseline_data, required_fields{k})
            error('Baseline file %s is missing field %s.', ...
                baseline_file, required_fields{k});
        end
    end

    if ~strcmp(char(string(baseline_data.stim_tag)), stim_tag)
        error(['Baseline stim_tag in file does not match the request.\n' ...
            'File: %s\nExpected: %s\nFound: %s'], ...
            baseline_file, stim_tag, char(string(baseline_data.stim_tag)));
    end

    if ~same_numeric_vector_local( ...
            baseline_data.analysis_window, requested_window)
        error(['Baseline analysis_window in file does not match the request. ' ...
            'File: %s'], baseline_file);
    end

    if ~numeric_scalar_equal_local( ...
            baseline_data.bin_size, requested_bin_size)
        error(['Baseline bin_size in file does not match the request. ' ...
            'File: %s'], baseline_file);
    end
end

function baseline = prepare_baseline_for_gpl( ...
        baseline_data, baseline_source, gpl_data, used_unit_ids, ...
        stim_name_trial, grating_dir_trial, plaid_dir_trial, ...
        dir1_trial, dir2_trial, nTrial)
% Validate and align one baseline file to the selected GPL units and trials.

    required_fields = { ...
        'stim_tag', ...
        'unit_ids', ...
        'analysis_window', ...
        'bin_size', ...
        'condition_index_per_trial', ...
        'conditions', ...
        'raw_fr'};

    for k = 1:numel(required_fields)
        if ~isfield(baseline_data, required_fields{k})
            error('Loaded baseline_data is missing field %s.', ...
                required_fields{k});
        end
    end

    if ~strcmp(char(string(baseline_data.stim_tag)), ...
            char(string(gpl_data.stim_tag)))
        error('Baseline and GPL stimulus tags do not match.');
    end

    baseline_condition_index = ...
        double(baseline_data.condition_index_per_trial(:));

    gpl_condition_index = ...
        double(gpl_data.condition_index_per_trial(:));

    if numel(baseline_condition_index) ~= nTrial
        error(['Baseline trial count from condition_index_per_trial (%d) ' ...
            'does not match GPL trial count (%d).'], ...
            numel(baseline_condition_index), nTrial);
    end

    same_condition_index = same_value_vector_local( ...
        baseline_condition_index, gpl_condition_index);

    if ~all(same_condition_index)
        mismatch = find(~same_condition_index, 1);
        error(['Baseline and GPL condition_index_per_trial differ. ' ...
            'First mismatch is trial %d.'], mismatch);
    end

    [base_stim_name, base_grating_dir, base_plaid_dir, ...
        base_dir1, base_dir2] = ...
        get_gpl_trial_information( ...
        baseline_data.conditions, ...
        baseline_condition_index, ...
        nTrial);

    assert_same_trial_text( ...
        base_stim_name, stim_name_trial, 'stim_name');
    assert_same_trial_angles( ...
        base_grating_dir, grating_dir_trial, 'grating_dir');
    assert_same_trial_angles( ...
        base_plaid_dir, plaid_dir_trial, 'plaid_dir');
    assert_same_trial_angles( ...
        base_dir1, dir1_trial, 'dir1');
    assert_same_trial_angles( ...
        base_dir2, dir2_trial, 'dir2');

    baseline_all_unit_ids = double(baseline_data.unit_ids(:));

    if numel(unique(baseline_all_unit_ids)) ~= ...
            numel(baseline_all_unit_ids)
        error('baseline_data.unit_ids contains duplicates.');
    end

    [found, baseline_unit_index] = ...
        ismember(used_unit_ids, baseline_all_unit_ids);

    if any(~found)
        missing = used_unit_ids(~found);
        error(['%d selected GPL units are missing from the baseline file. ' ...
            'Example missing unit ID: %g'], ...
            numel(missing), missing(1));
    end

    baseline_raw_fr_all = double(baseline_data.raw_fr);

    if size(baseline_raw_fr_all, 1) ~= numel(baseline_all_unit_ids)
        error(['First dimension of baseline raw_fr does not match the ' ...
            'number of baseline unit IDs.']);
    end

    if size(baseline_raw_fr_all, 2) ~= nTrial
        error(['Second dimension of baseline raw_fr (%d) does not match ' ...
            'GPL trial count (%d).'], ...
            size(baseline_raw_fr_all, 2), nTrial);
    end

    [selected_raw_fr_bin, response_fr_trial] = ...
        select_and_average_raw_fr( ...
        baseline_raw_fr_all, ...
        baseline_unit_index, ...
        nTrial, ...
        'baseline raw_fr');

    baseline = struct();
    baseline.stim_tag = char(string(baseline_data.stim_tag));
    baseline.analysis_window = ...
        double(baseline_data.analysis_window(:)');
    baseline.bin_size = double(baseline_data.bin_size);

    baseline.index_file = baseline_source.index_file;
    baseline.data_file = baseline_source.data_file;
    baseline.index_entry_number = ...
        baseline_source.index_entry_number;
    baseline.index_entry = baseline_source.index_entry;

    baseline.all_unit_ids = baseline_all_unit_ids;
    baseline.unit_index = baseline_unit_index(:);
    baseline.used_unit_ids = used_unit_ids(:);

    baseline.raw_fr_bin = selected_raw_fr_bin;
    baseline.response_fr_trial = response_fr_trial;

    baseline.condition_index_per_trial = baseline_condition_index;
    baseline.conditions = baseline_data.conditions;
end

function [selected_raw_fr_bin, response_fr_trial] = ...
        select_and_average_raw_fr( ...
        raw_fr_all, unit_index, nTrial, label_text)
% Select unit rows and average equal-duration firing-rate bins per trial.

    if ~(ismatrix(raw_fr_all) || ndims(raw_fr_all) == 3)
        error('%s must be unit x trial or unit x trial x bin.', label_text);
    end

    if size(raw_fr_all, 2) ~= nTrial
        error('%s trial dimension does not match nTrial.', label_text);
    end

    if ismatrix(raw_fr_all)
        selected_raw_fr_bin = raw_fr_all(unit_index, :);
        response_fr_trial = selected_raw_fr_bin;
    else
        selected_raw_fr_bin = raw_fr_all(unit_index, :, :);
        response_fr_trial = mean(selected_raw_fr_bin, 3, 'omitnan');
        response_fr_trial = reshape( ...
            response_fr_trial, ...
            [numel(unit_index), nTrial]);
    end
end

function assert_same_trial_text(a, b, field_name)
% Require identical trial-wise text labels, ignoring letter case.

    a = string(a(:));
    b = string(b(:));

    if numel(a) ~= numel(b)
        error('Trial-wise %s vectors have different lengths.', field_name);
    end

    same = strcmpi(strtrim(a), strtrim(b));

    if any(~same)
        idx = find(~same, 1);
        error(['Baseline and GPL trial-wise %s differ at trial %d. ' ...
            'Baseline: %s; GPL: %s'], ...
            field_name, idx, char(a(idx)), char(b(idx)));
    end
end

function assert_same_trial_angles(a, b, field_name)
% Require identical trial-wise angles, treating paired NaNs as equal.

    a = double(a(:));
    b = double(b(:));

    if numel(a) ~= numel(b)
        error('Trial-wise %s vectors have different lengths.', field_name);
    end

    both_nan = isnan(a) & isnan(b);
    both_finite_equal = angle_equal(a, b);
    same = both_nan | both_finite_equal;

    if any(~same)
        idx = find(~same, 1);
        error(['Baseline and GPL trial-wise %s differ at trial %d. ' ...
            'Baseline: %.12g; GPL: %.12g'], ...
            field_name, idx, a(idx), b(idx));
    end
end

function tf = same_value_vector_local(a, b)
% Element-wise equality helper used for mismatch localization.

    a = double(a(:));
    b = double(b(:));

    if numel(a) ~= numel(b)
        tf = false(max(numel(a), numel(b)), 1);
        return;
    end

    tf = (a == b) | (isnan(a) & isnan(b));
end

function tf = same_numeric_vector_local(a, b)
% Compare two finite numeric vectors with a small tolerance.

    a = double(a(:));
    b = double(b(:));

    if numel(a) ~= numel(b)
        tf = false;
        return;
    end

    if isempty(a)
        tf = true;
        return;
    end

    if any(~isfinite(a)) || any(~isfinite(b))
        tf = isequaln(a, b);
        return;
    end

    tf = all(abs(a - b) <= 1e-12);
end

function tf = numeric_scalar_equal_local(a, b)
% Compare two finite numeric scalars with a small tolerance.

    tf = isnumeric(a) && isnumeric(b) && ...
        isscalar(a) && isscalar(b) && ...
        isfinite(a) && isfinite(b) && ...
        abs(double(a) - double(b)) <= 1e-12;
end

function filename_out = ...
        append_suffix_before_extension(filename_in, suffix)
% Add a suffix immediately before a filename extension.

    [folder_part, base_name, extension] = ...
        fileparts(char(filename_in));

    filename_only = [base_name char(suffix) extension];

    if isempty(folder_part)
        filename_out = filename_only;
    else
        filename_out = fullfile(folder_part, filename_only);
    end
end

function validate_gpl_bined_data(gpl_data)
% Validate the fields required from one bined_data_allruns GPL entry.

    required_fields = { ...
        'stim_tag', ...
        'unit_ids', ...
        'unit_depth_um', ...
        'unit_channel', ...
        'analysis_window', ...
        'bin_size', ...
        'bin_edges', ...
        'bin_centers', ...
        'condition_index_per_trial', ...
        'conditions', ...
        'raw_fr'};

    for k = 1:numel(required_fields)
        f = required_fields{k};
        if ~isfield(gpl_data, f)
            error('Required field missing from GPL bined data: %s', f);
        end
    end

    if ~(ismatrix(gpl_data.raw_fr) || ndims(gpl_data.raw_fr) == 3)
        error('gpl_data.raw_fr must be unit x trial or unit x trial x bin.');
    end

    if ~isstruct(gpl_data.conditions)
        error('gpl_data.conditions must be a struct array.');
    end

    if ~isnumeric(gpl_data.condition_index_per_trial)
        error('gpl_data.condition_index_per_trial must be numeric.');
    end

    if numel(gpl_data.analysis_window) ~= 2 || ...
            gpl_data.analysis_window(2) <= gpl_data.analysis_window(1)
        error('gpl_data.analysis_window must be [start end] with end > start.');
    end
end

function v = get_optional_unit_vector(S, field_name, nUnit)
% Read an optional unit-level vector; return NaN if invalid or absent.

    if isfield(S, field_name)
        v = double(S.(field_name));
        v = v(:);
        if numel(v) ~= nUnit
            warning('%s length does not match nUnit. Filling with NaN.', ...
                field_name);
            v = nan(nUnit, 1);
        end
    else
        warning('%s is absent. Filling with NaN.', field_name);
        v = nan(nUnit, 1);
    end
end

function [stim_name_trial, grating_dir_trial, plaid_dir_trial, ...
        dir1_trial, dir2_trial] = get_gpl_trial_information( ...
        conditions, condition_index_per_trial, nTrial)
% Reconstruct trial-wise GPL labels from the condition structure.
%
% Required condition fields:
%   stim_name, grating_dir, plaid_dir, dir1, dir2
%
% dir1 and dir2 are used only to detect the common plaid component
% separation. Their order is not important.

    condition_index_per_trial = double(condition_index_per_trial(:));
    if numel(condition_index_per_trial) ~= nTrial
        error(['condition_index_per_trial length (%d) does not match ' ...
            'the GPL trial count (%d).'], ...
            numel(condition_index_per_trial), nTrial);
    end

    stim_field = find_field_case_insensitive(conditions, {'stim_name'});
    gdir_field = find_field_case_insensitive(conditions, {'grating_dir'});
    pdir_field = find_field_case_insensitive(conditions, {'plaid_dir'});
    dir1_field = find_field_case_insensitive(conditions, {'dir1'});
    dir2_field = find_field_case_insensitive(conditions, {'dir2'});

    if isempty(stim_field)
        error('No stim_name field found in GPL conditions.');
    end
    if isempty(gdir_field)
        error('No grating_dir field found in GPL conditions.');
    end
    if isempty(pdir_field)
        error('No plaid_dir field found in GPL conditions.');
    end
    if isempty(dir1_field)
        error('No dir1 field found in GPL conditions.');
    end
    if isempty(dir2_field)
        error('No dir2 field found in GPL conditions.');
    end

    stim_name_trial = strings(nTrial, 1);
    grating_dir_trial = nan(nTrial, 1);
    plaid_dir_trial = nan(nTrial, 1);
    dir1_trial = nan(nTrial, 1);
    dir2_trial = nan(nTrial, 1);

    nCond = numel(conditions);
    for t = 1:nTrial
        c = condition_index_per_trial(t);
        if ~isfinite(c) || c ~= round(c) || c < 1 || c > nCond
            error('Invalid condition index at trial %d: %g', t, c);
        end

        stim_name_trial(t) = get_text_scalar_from_struct( ...
            conditions(c), stim_field);
        grating_dir_trial(t) = get_numeric_scalar_from_struct( ...
            conditions(c), gdir_field);
        plaid_dir_trial(t) = get_numeric_scalar_from_struct( ...
            conditions(c), pdir_field);
        dir1_trial(t) = get_numeric_scalar_from_struct( ...
            conditions(c), dir1_field);
        dir2_trial(t) = get_numeric_scalar_from_struct( ...
            conditions(c), dir2_field);
    end

    % Preserve non-integer direction designs. Only canonicalize to [0, 360).
    grating_dir_trial = canonical_angle_deg(grating_dir_trial);
    plaid_dir_trial = canonical_angle_deg(plaid_dir_trial);
    dir1_trial = canonical_angle_deg(dir1_trial);
    dir2_trial = canonical_angle_deg(dir2_trial);
end

function field_name = find_field_case_insensitive(S, candidates)
% Case-insensitive field-name lookup.

    field_name = '';
    if isempty(S) || ~isstruct(S)
        return;
    end

    fn = fieldnames(S);
    fn_lower = lower(fn);

    for k = 1:numel(candidates)
        idx = find(strcmp(fn_lower, lower(candidates{k})), 1);
        if ~isempty(idx)
            field_name = fn{idx};
            return;
        end
    end
end

function x = get_numeric_scalar_from_struct(S, field_name)
% Extract one numeric scalar, allowing NaN values.

    val = S.(field_name);

    if isnumeric(val) || islogical(val)
        if isempty(val) || numel(val) ~= 1
            error('Field %s is not a scalar.', field_name);
        end
        x = double(val);
        return;
    end

    if isstring(val)
        if isempty(val) || numel(val) ~= 1
            error('Field %s is not a scalar string.', field_name);
        end
        x = str2double(val);
        return;
    end

    if ischar(val)
        x = str2double(val);
        return;
    end

    error('Field %s has unsupported type.', field_name);
end

function txt = get_text_scalar_from_struct(S, field_name)
% Extract one text scalar and return it as a string scalar.

    val = S.(field_name);

    if isstring(val)
        if numel(val) ~= 1
            error('Field %s is not a scalar string.', field_name);
        end
        txt = val;
    elseif ischar(val)
        txt = string(val);
    elseif iscell(val)
        if numel(val) ~= 1
            error('Field %s is not a scalar cell.', field_name);
        end
        txt = string(val{1});
    elseif iscategorical(val)
        if numel(val) ~= 1
            error('Field %s is not a scalar categorical value.', field_name);
        end
        txt = string(val);
    else
        error('Field %s has unsupported text type.', field_name);
    end

    txt = strtrim(txt);
end

function a = canonical_angle_deg(a, doRound)
% Convert finite angles in degrees to canonical [0, 360).

    if nargin < 2
        doRound = false;
    end

    if doRound
        finite_mask = isfinite(a);
        a(finite_mask) = round(a(finite_mask));
    end

    a = mod(a, 360);
    tol = 1e-10;
    a(abs(a) < tol) = 0;
    a(abs(a - 360) < tol) = 0;
end

function directions = unique_angles_deg(a)
% Return sorted unique canonical directions without assuming fixed spacing.

    a = canonical_angle_deg(double(a(:)));
    a = sort(a(isfinite(a)));

    if isempty(a)
        directions = zeros(1, 0);
        return;
    end

    directions = a(1);
    for k = 2:numel(a)
        if ~angle_equal(a(k), directions(end))
            directions(end+1) = a(k); %#ok<AGROW>
        end
    end

    directions = directions(:)';
end

function [separation_deg, separation_per_trial] = ...
        detect_plaid_component_separation(dir1_trial, dir2_trial, is_plaid)
% Detect one common minimum circular separation between plaid components.
%
% This is invariant to whether the two component directions are stored as
% (dir1, dir2) or (dir2, dir1).

    dir1_trial = double(dir1_trial(:));
    dir2_trial = double(dir2_trial(:));
    is_plaid = logical(is_plaid(:));

    if numel(dir1_trial) ~= numel(dir2_trial) || ...
            numel(dir1_trial) ~= numel(is_plaid)
        error('dir1, dir2, and is_plaid must have the same length.');
    end

    if any(is_plaid & (~isfinite(dir1_trial) | ~isfinite(dir2_trial)))
        bad_trial = find(is_plaid & ...
            (~isfinite(dir1_trial) | ~isfinite(dir2_trial)), 1);
        error(['Cannot detect plaid component separation because plaid ' ...
            'trial %d has nonfinite dir1 or dir2.'], bad_trial);
    end

    separation_per_trial = nan(numel(is_plaid), 1);
    plaid_delta = mod(dir1_trial(is_plaid) - dir2_trial(is_plaid) + 180, ...
        360) - 180;
    plaid_separation = abs(plaid_delta);
    separation_per_trial(is_plaid) = plaid_separation;

    if isempty(plaid_separation)
        error('No plaid trials are available for component-separation detection.');
    end

    tol = 1e-8;
    if any(plaid_separation <= tol)
        bad_trial_rel = find(plaid_separation <= tol, 1);
        plaid_trials = find(is_plaid);
        error(['Invalid plaid component separation at trial %d: dir1 and ' ...
            'dir2 are identical.'], plaid_trials(bad_trial_rel));
    end

    if any(plaid_separation >= 180 - tol)
        bad_trial_rel = find(plaid_separation >= 180 - tol, 1);
        plaid_trials = find(is_plaid);
        error(['Invalid or ambiguous plaid component separation at trial %d: ' ...
            'the minimum circular separation is %.12g degrees.'], ...
            plaid_trials(bad_trial_rel), plaid_separation(bad_trial_rel));
    end

    separation_deg = median(plaid_separation);
    inconsistent = abs(plaid_separation - separation_deg) > tol;
    if any(inconsistent)
        unique_sep = unique(round(plaid_separation * 1e8) / 1e8);
        error(['Plaid component separation is not constant across trials. ' ...
            'Detected separations (deg): %s'], mat2str(unique_sep(:)'));
    end

    % Use the common measured value rather than a user-entered parameter.
    % The median is robust to tiny floating-point residue.
end

function [mean_fr, sd_fr, sem_fr, n_trials, n_valid_trials] = ...
        compute_direction_tuning( ...
        response_fr_trial, direction_trial, trial_type_mask, directions)
% Compute mean, SD, and SEM for each direction.
%
% response_fr_trial: unit x trial
% direction_trial   : trial x 1
% trial_type_mask   : trial x 1
% directions        : 1 x nDirection

    [nUnit, nTrial] = size(response_fr_trial);
    direction_trial = direction_trial(:);
    trial_type_mask = logical(trial_type_mask(:));

    if numel(direction_trial) ~= nTrial || numel(trial_type_mask) ~= nTrial
        error('Trial metadata length does not match response_fr_trial.');
    end

    nDir = numel(directions);
    mean_fr = nan(nUnit, nDir);
    sd_fr = nan(nUnit, nDir);
    sem_fr = nan(nUnit, nDir);
    n_trials = zeros(1, nDir);
    n_valid_trials = zeros(nUnit, nDir);

    for d = 1:nDir
        take = trial_type_mask & angle_equal(direction_trial, directions(d));
        n_trials(d) = sum(take);

        if n_trials(d) == 0
            continue;
        end

        X = response_fr_trial(:, take);
        mean_fr(:, d) = mean(X, 2, 'omitnan');
        sd_fr(:, d) = std(X, 0, 2, 'omitnan');
        n_valid_trials(:, d) = sum(isfinite(X), 2);

        denom = sqrt(n_valid_trials(:, d));
        sem_fr(:, d) = sd_fr(:, d) ./ denom;
        sem_fr(n_valid_trials(:, d) == 0, d) = NaN;
    end
end

function tf = angle_equal(a, b)
% Circular angle equality with a small numerical tolerance.

    tol = 1e-8;
    delta = mod(a - b + 180, 360) - 180;
    tf = isfinite(a) & isfinite(b) & abs(delta) < tol;
end

function out = compute_grating_selectivity( ...
        mean_fr, directions, use_absolute_osi_denominator)
% Compute DI and vector-based OSI from one grating mean tuning curve.
%
% In raw mode:
%   DI  = 1 - Rnull/Ropt
%   OSI = |sum R(theta) exp(i*2*theta)| / sum R(theta)
%
% In spontaneous-subtracted mode, mean_fr is G(theta)-B(theta):
%   preferred direction is selected from G-B;
%   DI is valid only when Ropt > 0;
%   OSI denominator is sum(abs(G-B)).
%
% OSI is calculated directly from all measured directions. Opposite
% directions are not explicitly averaged or merged before the vector sum.
%
% DI never uses interpolation. Every measured grating direction must have
% an exactly measured direction 180 degrees away; otherwise this function
% raises an error before processing neurons.

    [nUnit, nDir] = size(mean_fr);
    directions = directions(:)';

    if numel(directions) ~= nDir
        error('Direction count does not match grating tuning columns.');
    end

    use_absolute_osi_denominator = ...
        logical(use_absolute_osi_denominator);

    % Precompute and strictly validate the opposite-direction mapping.
    opposite_index = nan(1, nDir);

    for d = 1:nDir
        required_null_dir = mod(directions(d) + 180, 360);
        idx = find(angle_equal(directions, required_null_dir));

        if isempty(idx)
            error(['Cannot calculate DI because grating direction %.12g deg ' ...
                'does not have a measured opposite direction %.12g deg. ' ...
                'Interpolation is disabled.'], ...
                directions(d), required_null_dir);
        end

        if numel(idx) > 1
            error(['Cannot calculate DI because opposite direction %.12g deg ' ...
                'matches multiple grating-direction columns.'], ...
                required_null_dir);
        end

        opposite_index(d) = idx;
    end

    preferred_direction = nan(nUnit, 1);
    null_direction = nan(nUnit, 1);

    preferred_direction_index = nan(nUnit, 1);
    null_direction_index = nan(nUnit, 1);

    Ropt_fr = nan(nUnit, 1);
    Rnull_fr = nan(nUnit, 1);

    DI = nan(nUnit, 1);
    DI_valid = false(nUnit, 1);
    DI_excluded_nonpositive_opt = false(nUnit, 1);

    OSI = nan(nUnit, 1);
    preferred_orientation = nan(nUnit, 1);

    orientation_vector = ...
        complex(nan(nUnit, 1), nan(nUnit, 1));

    OSI_denominator = nan(nUnit, 1);
    OSI_valid = false(nUnit, 1);

    for u = 1:nUnit
        R = mean_fr(u, :);
        finite_mask = isfinite(R) & isfinite(directions);

        %% Direction index
        if any(finite_mask)
            finite_idx = find(finite_mask);

            [rmax, local_idx] = max(R(finite_mask));
            pref_idx = finite_idx(local_idx);  % first maximum if tied
            null_idx = opposite_index(pref_idx);

            preferred_direction(u) = directions(pref_idx);
            null_direction(u) = directions(null_idx);

            preferred_direction_index(u) = pref_idx;
            null_direction_index(u) = null_idx;

            Ropt_fr(u) = rmax;

            if isfinite(R(null_idx))
                Rnull_fr(u) = R(null_idx);
            end

            if isfinite(rmax) && ...
                    rmax > 0 && ...
                    isfinite(R(null_idx))

                DI(u) = 1 - R(null_idx) / rmax;
                DI_valid(u) = true;

            elseif isfinite(rmax) && rmax <= 0

                DI_excluded_nonpositive_opt(u) = true;
            end
        end

        %% Orientation selectivity index
        if any(finite_mask)
            Ruse = R(finite_mask);
            theta = directions(finite_mask);

            if use_absolute_osi_denominator
                denominator = sum(abs(Ruse));
            else
                denominator = sum(Ruse);
            end

            OSI_denominator(u) = denominator;

            if isfinite(denominator) && denominator > 0
                vec = sum( ...
                    Ruse .* exp(1i * 2 * deg2rad(theta)));

                OSI(u) = abs(vec) / denominator;
                orientation_vector(u) = vec;
                OSI_valid(u) = true;

                if abs(vec) > 0
                    preferred_orientation(u) = ...
                        mod(rad2deg(angle(vec)) / 2, 180);
                end
            end
        end
    end

    DI_finite = DI(isfinite(DI));
    OSI_finite = OSI(isfinite(OSI));

    out = struct();

    out.preferred_direction = preferred_direction;
    out.null_direction = null_direction;
    out.preferred_direction_index = preferred_direction_index;
    out.null_direction_index = null_direction_index;
    out.opposite_direction_index = opposite_index;

    out.Ropt_fr = Ropt_fr;
    out.Rnull_fr = Rnull_fr;

    out.DI = DI;
    out.DI_valid = DI_valid;
    out.DI_excluded_nonpositive_opt = ...
        DI_excluded_nonpositive_opt;
    out.DI_mean = mean(DI_finite, 'omitnan');
    out.DI_median = median(DI_finite, 'omitnan');
    out.DI_n_valid = numel(DI_finite);
    out.DI_n_above_1p6 = sum(DI_finite > 1.6);

    out.preferred_orientation = preferred_orientation;
    out.orientation_vector = orientation_vector;
    out.OSI_denominator = OSI_denominator;

    out.OSI_denominator_uses_absolute_response = ...
        use_absolute_osi_denominator;

    out.OSI = OSI;
    out.OSI_valid = OSI_valid;
    out.OSI_mean = mean(OSI_finite, 'omitnan');
    out.OSI_median = median(OSI_finite, 'omitnan');
    out.OSI_n_valid = numel(OSI_finite);
end

function out = compute_pattern_component_analysis( ...
        grating_mean_fr, grating_directions, ...
        plaid_mean_fr, plaid_directions, ...
        component_separation_deg, z_threshold, ...
        subtract_spontaneous, grating_baseline_mean_fr)
% Build pattern/component predictors and compute correlation-based metrics.
%
% The actual plaid response and pattern prediction remain raw:
%   D(theta) = measured raw plaid firing rate
%   P(theta) = raw G(theta)
%
% Without baseline subtraction:
%   C(theta) = G1 + G2
%
% With baseline subtraction:
%   C(theta) = (G1-B1) + (G2-B2) + (B1+B2)/2
%            = G1 + G2 - (B1+B2)/2
%
% No interpolation is used.

    [nUnit, nGdir] = size(grating_mean_fr);
    [nUnitP, nPdir] = size(plaid_mean_fr);

    if nUnitP ~= nUnit
        error('Grating and plaid tuning matrices have different unit counts.');
    end

    grating_directions = grating_directions(:)';
    plaid_directions = plaid_directions(:)';

    if numel(grating_directions) ~= nGdir
        error('grating_directions does not match grating tuning columns.');
    end

    if numel(plaid_directions) ~= nPdir
        error('plaid_directions does not match plaid tuning columns.');
    end

    subtract_spontaneous = logical(subtract_spontaneous);

    if subtract_spontaneous
        if ~isequal(size(grating_baseline_mean_fr), size(grating_mean_fr))
            error(['grating_baseline_mean_fr must match grating_mean_fr ' ...
                'when spontaneous subtraction is enabled.']);
        end
    end

    if ~isscalar(component_separation_deg) || ...
            ~isfinite(component_separation_deg) || ...
            component_separation_deg <= 0 || ...
            component_separation_deg >= 180

        error(['component_separation_deg must be a finite scalar strictly ' ...
            'between 0 and 180 degrees.']);
    end

    half_sep = component_separation_deg / 2;

    component_direction_1 = ...
        mod(plaid_directions - half_sep, 360);

    component_direction_2 = ...
        mod(plaid_directions + half_sep, 360);

    pattern_prediction = nan(nUnit, nPdir);
    component_prediction = nan(nUnit, nPdir);

    component_raw_response_1 = nan(nUnit, nPdir);
    component_raw_response_2 = nan(nUnit, nPdir);

    component_baseline_1 = nan(nUnit, nPdir);
    component_baseline_2 = nan(nUnit, nPdir);

    component_evoked_response_1 = nan(nUnit, nPdir);
    component_evoked_response_2 = nan(nUnit, nPdir);

    component_baseline_addback = nan(nUnit, nPdir);

    pattern_grating_index = nan(1, nPdir);
    component1_grating_index = nan(1, nPdir);
    component2_grating_index = nan(1, nPdir);

    % Strictly require every direction used by P(theta) and C(theta) to
    % have been measured in the grating run. No interpolation is allowed.
    for d = 1:nPdir
        pattern_idx = ...
            require_unique_direction_index( ...
            grating_directions, ...
            plaid_directions(d), ...
            sprintf( ...
            'pattern prediction for plaid direction %.12g deg', ...
            plaid_directions(d)));

        comp1_idx = ...
            require_unique_direction_index( ...
            grating_directions, ...
            component_direction_1(d), ...
            sprintf([ ...
            'component prediction for plaid direction %.12g deg ' ...
            '(theta - alpha/2)'], ...
            plaid_directions(d)));

        comp2_idx = ...
            require_unique_direction_index( ...
            grating_directions, ...
            component_direction_2(d), ...
            sprintf([ ...
            'component prediction for plaid direction %.12g deg ' ...
            '(theta + alpha/2)'], ...
            plaid_directions(d)));

        pattern_grating_index(d) = pattern_idx;
        component1_grating_index(d) = comp1_idx;
        component2_grating_index(d) = comp2_idx;

        pattern_prediction(:, d) = ...
            grating_mean_fr(:, pattern_idx);

        G1 = grating_mean_fr(:, comp1_idx);
        G2 = grating_mean_fr(:, comp2_idx);

        component_raw_response_1(:, d) = G1;
        component_raw_response_2(:, d) = G2;

        if subtract_spontaneous
            B1 = grating_baseline_mean_fr(:, comp1_idx);
            B2 = grating_baseline_mean_fr(:, comp2_idx);

            addback = (B1 + B2) / 2;

            component_baseline_1(:, d) = B1;
            component_baseline_2(:, d) = B2;

            component_evoked_response_1(:, d) = G1 - B1;
            component_evoked_response_2(:, d) = G2 - B2;

            component_baseline_addback(:, d) = addback;

            component_prediction(:, d) = ...
                (G1 - B1) + ...
                (G2 - B2) + ...
                addback;
        else
            component_prediction(:, d) = G1 + G2;
        end
    end

    rp = nan(nUnit, 1);
    rc = nan(nUnit, 1);
    rpc = nan(nUnit, 1);

    Rp = nan(nUnit, 1);
    Rc = nan(nUnit, 1);

    Zp = nan(nUnit, 1);
    Zc = nan(nUnit, 1);
    PI = nan(nUnit, 1);

    n_valid_directions = zeros(nUnit, 1);
    partial_corr_valid = false(nUnit, 1);
    fisher_z_clipped = false(nUnit, 1);

    for u = 1:nUnit
        D = plaid_mean_fr(u, :);
        P = pattern_prediction(u, :);
        C = component_prediction(u, :);

        valid = isfinite(D) & isfinite(P) & isfinite(C);

        nValid = sum(valid);
        n_valid_directions(u) = nValid;

        if nValid < 4
            continue;
        end

        Dv = D(valid);
        Pv = P(valid);
        Cv = C(valid);

        rp(u) = pearson_corr_safe(Dv, Pv);
        rc(u) = pearson_corr_safe(Dv, Cv);
        rpc(u) = pearson_corr_safe(Pv, Cv);

        if ~all(isfinite([rp(u), rc(u), rpc(u)]))
            continue;
        end

        denom_p = ...
            (1 - rc(u)^2) * ...
            (1 - rpc(u)^2);

        denom_c = ...
            (1 - rp(u)^2) * ...
            (1 - rpc(u)^2);

        if denom_p <= 0 || denom_c <= 0
            continue;
        end

        Rp(u) = ...
            (rp(u) - rc(u) * rpc(u)) / ...
            sqrt(denom_p);

        Rc(u) = ...
            (rc(u) - rp(u) * rpc(u)) / ...
            sqrt(denom_c);

        % Remove tiny numerical excursions outside the correlation range.
        Rp(u) = min(max(Rp(u), -1), 1);
        Rc(u) = min(max(Rc(u), -1), 1);

        partial_corr_valid(u) = true;

        % atanh is infinite at exactly +/-1. Clip only for the Fisher-Z
        % calculation so a numerically perfect fit remains plottable.
        clip_eps = 1e-12;

        Rp_for_z = ...
            min(max(Rp(u), -1 + clip_eps), 1 - clip_eps);

        Rc_for_z = ...
            min(max(Rc(u), -1 + clip_eps), 1 - clip_eps);

        fisher_z_clipped(u) = ...
            (Rp_for_z ~= Rp(u)) || ...
            (Rc_for_z ~= Rc(u));

        z_scale = sqrt(nValid - 3);

        Zp(u) = atanh(Rp_for_z) * z_scale;
        Zc(u) = atanh(Rc_for_z) * z_scale;
        PI(u) = Zp(u) - Zc(u);
    end

    valid_classification = ...
        isfinite(Zp) & ...
        isfinite(Zc) & ...
        isfinite(PI);

    is_pattern = ...
        valid_classification & ...
        (Zp > z_threshold) & ...
        ((Zp - Zc) > z_threshold);

    is_component = ...
        valid_classification & ...
        (Zc > z_threshold) & ...
        ((Zc - Zp) > z_threshold);

    is_unclassified = ...
        valid_classification & ...
        ~is_pattern & ...
        ~is_component;

    is_invalid = ~valid_classification;

    class_label = strings(nUnit, 1);
    class_label(is_pattern) = 'pattern';
    class_label(is_component) = 'component';
    class_label(is_unclassified) = 'unclassified';
    class_label(is_invalid) = 'invalid';

    out = struct();

    out.actual_response = plaid_mean_fr;
    out.actual_response_is_raw = true;

    out.pattern_prediction = pattern_prediction;
    out.pattern_prediction_is_raw = true;

    out.component_prediction = component_prediction;
    out.component_prediction_uses_baseline = ...
        subtract_spontaneous;

    out.component_separation_deg = ...
        component_separation_deg;

    out.half_component_separation_deg = half_sep;
    out.interpolation_used = false;
    out.n_total_directions = nPdir;

    out.component_direction_1 = component_direction_1;
    out.component_direction_2 = component_direction_2;

    out.pattern_grating_index = pattern_grating_index;
    out.component1_grating_index = component1_grating_index;
    out.component2_grating_index = component2_grating_index;

    out.component_raw_response_1 = component_raw_response_1;
    out.component_raw_response_2 = component_raw_response_2;

    out.component_baseline_1 = component_baseline_1;
    out.component_baseline_2 = component_baseline_2;

    out.component_evoked_response_1 = ...
        component_evoked_response_1;

    out.component_evoked_response_2 = ...
        component_evoked_response_2;

    out.component_baseline_addback = ...
        component_baseline_addback;

    out.rp = rp;
    out.rc = rc;
    out.rpc = rpc;

    out.Rp = Rp;
    out.Rc = Rc;

    out.Zp = Zp;
    out.Zc = Zc;
    out.PI = PI;

    out.n_valid_directions = n_valid_directions;
    out.partial_corr_valid = partial_corr_valid;
    out.fisher_z_clipped = fisher_z_clipped;

    out.pattern_z_threshold = z_threshold;

    out.is_pattern = is_pattern;
    out.is_component = is_component;
    out.is_unclassified = is_unclassified;
    out.is_invalid = is_invalid;
    out.class_label = class_label;
end

function idx = require_unique_direction_index( ...
        measured_directions, required_direction, context_text)
% Return the unique measured-direction index required by one calculation.
% Missing directions are errors because interpolation is intentionally off.

    measured_directions = measured_directions(:)';
    required_direction = mod(required_direction, 360);

    match = find(angle_equal( ...
        measured_directions, required_direction));

    if isempty(match)
        error(['Cannot construct %s because required grating direction ' ...
            '%.12g deg was not measured. Interpolation is disabled.'], ...
            context_text, required_direction);
    end

    if numel(match) > 1
        error(['Cannot construct %s because required grating direction ' ...
            '%.12g deg matches multiple measured direction columns.'], ...
            context_text, required_direction);
    end

    idx = match;
end

function r = pearson_corr_safe(x, y)
% Pearson correlation with explicit checks for constant vectors.

    x = double(x(:));
    y = double(y(:));

    valid = isfinite(x) & isfinite(y);
    x = x(valid);
    y = y(valid);

    if numel(x) < 2
        r = NaN;
        return;
    end

    x = x - mean(x);
    y = y - mean(y);

    denom = sqrt(sum(x.^2) * sum(y.^2));

    if denom <= 0 || ~isfinite(denom)
        r = NaN;
        return;
    end

    r = sum(x .* y) / denom;
    r = min(max(r, -1), 1);
end

function order = get_depth_desc_order(unit_depth_um, nUnit)
% Sort by descending depth; ties retain original unit order; NaNs last.

    unit_depth_um = unit_depth_um(:);

    if numel(unit_depth_um) ~= nUnit
        unit_depth_um = nan(nUnit, 1);
    end

    unit_index = (1:nUnit)';
    finite_depth = isfinite(unit_depth_um);

    finite_idx = unit_index(finite_depth);
    finite_depth_val = unit_depth_um(finite_depth);

    if isempty(finite_idx)
        order = unit_index;
        return;
    end

    sort_table = [-finite_depth_val, finite_idx];
    [~, sort_pos] = sortrows(sort_table, [1 2]);

    finite_order = finite_idx(sort_pos);
    nan_order = unit_index(~finite_depth);

    order = [finite_order; nan_order];
end

function err_matrix = select_error_matrix(tuning_struct, error_method)
% Return either SEM or SD for plotting.

    switch upper(error_method)
        case 'SEM'
            err_matrix = tuning_struct.sem_fr;

        case 'SD'
            err_matrix = tuning_struct.sd_fr;

        otherwise
            error('Unknown error_method: %s', error_method);
    end
end

function fig = plot_direction_tuning( ...
        directions, mean_fr, err_fr, plot_order, ...
        figure_title, visibility, panel_labels)
% Plot one compact direction-tuning subplot per neuron.
%
% Each neuron uses its own y-axis range, determined from that neuron's
% mean tuning curve and the displayed mean +/- SD or SEM error band.
%
% The lower limit is not forced to zero. A small padding is added above
% and below the displayed data so that the curve and error band are not
% clipped by the subplot boundaries.

    [nUnit, nDir] = size(mean_fr);
    directions = directions(:)';

    if numel(directions) ~= nDir
        error('Direction count does not match tuning matrix columns.');
    end

    if ~isequal(size(err_fr), size(mean_fr))
        error('Error matrix size does not match mean tuning matrix size.');
    end

    plot_order = double(plot_order(:));
    if isempty(plot_order) || any(~isfinite(plot_order)) || ...
            any(plot_order ~= round(plot_order)) || ...
            any(plot_order < 1 | plot_order > nUnit) || ...
            numel(unique(plot_order)) ~= numel(plot_order)
        error('plot_order must contain unique valid row indices.');
    end

    if ~iscell(panel_labels) || numel(panel_labels) ~= nUnit
        error('panel_labels must contain one title per tuning-matrix row.');
    end

    nPlot = numel(plot_order);
    nCols = ceil(sqrt(nPlot));
    nRows = ceil(nPlot / nCols);

    fig_width = max(900, 180 * nCols);
    fig_height = max(700, 180 * nRows);

    fig = figure( ...
        'Color', 'w', ...
        'Visible', visibility, ...
        'Position', [80 80 fig_width fig_height]);

    sgtitle(figure_title, 'Interpreter', 'none');

    % Embedded vertical padding for every individual neuron.
    ylim_padding_fraction = 0.10;

    for ii = 1:nPlot

        u = plot_order(ii);

        ax = subplot(nRows, nCols, ii, 'Parent', fig);
        hold(ax, 'on');
        title(ax, panel_labels{u}, 'Interpreter', 'none', ...
            'FontWeight', 'normal', 'FontSize', 8);

        r_mean = mean_fr(u, :);
        r_err = err_fr(u, :);

        % Do not truncate the lower error-band boundary at zero.
        r_upper = r_mean + r_err;
        r_lower = r_mean - r_err;

        %% Shaded SD or SEM region
        valid_band = ...
            isfinite(directions) & ...
            isfinite(r_upper) & ...
            isfinite(r_lower);

        if sum(valid_band) >= 2

            x_band = directions(valid_band);
            upper_use = r_upper(valid_band);
            lower_use = r_lower(valid_band);

            hBand = fill( ...
                ax, ...
                [x_band fliplr(x_band)], ...
                [upper_use fliplr(lower_use)], ...
                [0.75 0.75 0.75], ...
                'EdgeColor', 'none');

            uistack(hBand, 'bottom');
        end

        %% Mean tuning curve
        plot( ...
            ax, ...
            directions, ...
            r_mean, ...
            'Color', [0 0 0], ...
            'LineWidth', 1);

        xlim(ax, [0 360]);

        %% Set an independent y-axis range for this neuron
        local_values = [ ...
            r_mean(:); ...
            r_lower(:); ...
            r_upper(:)];

        local_values = local_values(isfinite(local_values));

        if isempty(local_values)

            local_ylim = [-0.5 0.5];

        else

            y_min = min(local_values);
            y_max = max(local_values);
            y_range = y_max - y_min;

            % Handle completely flat tuning curves.
            if y_range <= eps(max(abs([y_min, y_max, 1])))

                reference_scale = max(abs([y_min, y_max]));

                if reference_scale == 0
                    extra = 0.5;
                else
                    extra = 0.10 * reference_scale;
                end

            else

                extra = ylim_padding_fraction * y_range;

            end

            local_ylim = [ ...
                y_min - extra, ...
                y_max + extra];

            % Final protection against an invalid zero-width range.
            if local_ylim(2) <= local_ylim(1)
                local_ylim = [y_min - 0.5, y_max + 0.5];
            end
        end

        ylim(ax, local_ylim);

        box(ax, 'off');

        set( ...
            ax, ...
            'XTick', [], ...
            'YTick', []);
    end
end

function fig = plot_di_osi_distributions( ...
        DI, OSI, bin_edges, bar_width, ...
        group_name, visibility, baseline_subtracted)
% Plot DI and OSI probability distributions in a two-row figure.
% Bars are gray, separated, and outlined in black.
%
% In spontaneous-subtracted mode, regular DI bins cover 0 to 1.6.
% Every finite DI value greater than 1.6 is combined into one overflow bar
% labeled >1.6. Mean and median are calculated from all finite values,
% including the values represented by the overflow bar.
%
% Mean is marked by a solid vertical line. Median is marked by a dashed
% vertical line. Their numerical values are printed in each panel.

    DI = double(DI(:));
    OSI = double(OSI(:));

    DI = DI(isfinite(DI));
    OSI = OSI(isfinite(OSI));

    baseline_subtracted = logical(baseline_subtracted);
    bin_edges = double(bin_edges(:)');

    if numel(bin_edges) < 2 || ...
            any(~isfinite(bin_edges)) || ...
            any(diff(bin_edges) <= 0)
        error('bin_edges must be a strictly increasing finite vector.');
    end

    fig = figure( ...
        'Color', 'w', ...
        'Visible', visibility, ...
        'Position', [120 80 760 850]);

    tl = tiledlayout( ...
        fig, ...
        2, 1, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    %% DI distribution
    ax1 = nexttile(tl, 1);

    if baseline_subtracted
        di_regular_max = 1.6;

        [di_overflow_center, di_display_right] = ...
            plot_probability_bars_with_upper_overflow( ...
            ax1, ...
            DI, ...
            bin_edges, ...
            bar_width, ...
            di_regular_max);

        add_mean_median_markers( ...
            ax1, ...
            DI, ...
            0, ...
            di_display_right, ...
            di_regular_max, ...
            di_overflow_center);
    else
        plot_probability_bars( ...
            ax1, ...
            DI, ...
            bin_edges, ...
            bar_width);

        xlim(ax1, [bin_edges(1), bin_edges(end)]);

        add_mean_median_markers( ...
            ax1, ...
            DI, ...
            bin_edges(1), ...
            bin_edges(end), ...
            [], ...
            []);
    end

    xlabel(ax1, 'Direction index (DI)');
    ylabel(ax1, 'Proportion of cells');

    title( ...
        ax1, ...
        sprintf('DI distribution, n = %d', numel(DI)));

    box(ax1, 'off');

    %% OSI distribution
    ax2 = nexttile(tl, 2);

    plot_probability_bars( ...
        ax2, ...
        OSI, ...
        bin_edges, ...
        bar_width);

    xlim(ax2, [bin_edges(1), bin_edges(end)]);

    add_mean_median_markers( ...
        ax2, ...
        OSI, ...
        bin_edges(1), ...
        bin_edges(end), ...
        [], ...
        []);

    xlabel(ax2, 'Orientation selectivity index (OSI)');
    ylabel(ax2, 'Proportion of cells');

    title( ...
        ax2, ...
        sprintf('OSI distribution, n = %d', numel(OSI)));

    box(ax2, 'off');

    title( ...
        tl, ...
        sprintf('%s grating selectivity', group_name), ...
        'Interpreter', 'none');
end

function [overflow_center, display_right] = ...
        plot_probability_bars_with_upper_overflow( ...
        ax, values, base_bin_edges, bar_width, upper_limit)
% Plot regular probability bars through upper_limit and one overflow bar.
%
% The overflow bar is separated from the regular bins and represents all
% finite values strictly greater than upper_limit.

    values = double(values(:));
    values = values(isfinite(values));

    base_bin_edges = double(base_bin_edges(:)');
    bin_widths = diff(base_bin_edges);
    bin_width = median(bin_widths);

    if ~isfinite(bin_width) || bin_width <= 0 || ...
            any(abs(bin_widths - bin_width) > 1e-10)
        error(['base_bin_edges must have a constant positive spacing for ' ...
            'the DI overflow histogram.']);
    end

    if abs(base_bin_edges(1)) > 1e-10
        error('DI overflow histogram requires base_bin_edges to begin at 0.');
    end

    n_regular_bins_float = upper_limit / bin_width;
    n_regular_bins = round(n_regular_bins_float);

    if abs(n_regular_bins_float - n_regular_bins) > 1e-10
        error(['DI upper limit %.12g is not an integer multiple of the ' ...
            'histogram bin width %.12g.'], upper_limit, bin_width);
    end

    regular_edges = (0:n_regular_bins) * bin_width;
    regular_edges(end) = upper_limit;
    regular_centers = ...
        (regular_edges(1:end-1) + regular_edges(2:end)) / 2;

    regular_counts = histcounts(values, regular_edges);

    % DI should not be negative because Ropt is the maximal response, but
    % include any unexpected negative finite values in the first bar so the
    % displayed probabilities still sum to one.
    regular_counts(1) = regular_counts(1) + sum(values < regular_edges(1));

    overflow_count = sum(values > upper_limit);

    if isempty(values)
        regular_probability = zeros(size(regular_counts));
        overflow_probability = 0;
    else
        regular_probability = regular_counts / numel(values);
        overflow_probability = overflow_count / numel(values);
    end

    hold(ax, 'on');

    % Leave one empty-bin-width gap before the overflow category.
    overflow_center = upper_limit + 1.5 * bin_width;

    all_centers = [regular_centers, overflow_center];
    all_probability = [regular_probability, overflow_probability];

    bar( ...
        ax, ...
        all_centers, ...
        all_probability, ...
        bar_width, ...
        'FaceColor', [0.55 0.55 0.55], ...
        'EdgeColor', [0 0 0], ...
        'LineWidth', 0.8);

    display_right = overflow_center + 0.6 * bin_width;
    xlim(ax, [0, display_right]);

    numeric_ticks = [0, 0.4, 0.8, 1.2, upper_limit];
    numeric_ticks = numeric_ticks( ...
        numeric_ticks >= 0 & numeric_ticks <= upper_limit);

    tick_values = [numeric_ticks, overflow_center];
    tick_labels = arrayfun( ...
        @(x) sprintf('%g', x), ...
        numeric_ticks, ...
        'UniformOutput', false);

    tick_labels{end + 1} = sprintf('>%g', upper_limit);

    set( ...
        ax, ...
        'XTick', tick_values, ...
        'XTickLabel', tick_labels);
end

function add_mean_median_markers( ...
        ax, values, display_left, display_right, ...
        overflow_limit, overflow_center)
% Mark and print the mean and median of all finite values.
%
% For an overflow histogram, a center value above overflow_limit is drawn
% at overflow_center, while the text reports its true untruncated value.

    values = double(values(:));
    values = values(isfinite(values));

    if isempty(values)
        return;
    end

    mean_value = mean(values);
    median_value = median(values);

    mean_plot_x = center_value_to_display_position( ...
        mean_value, display_left, display_right, ...
        overflow_limit, overflow_center);

    median_plot_x = center_value_to_display_position( ...
        median_value, display_left, display_right, ...
        overflow_limit, overflow_center);

    xline( ...
        ax, ...
        mean_plot_x, ...
        '-', ...
        'Color', [0 0 0], ...
        'LineWidth', 1.3, ...
        'HandleVisibility', 'off');

    xline( ...
        ax, ...
        median_plot_x, ...
        '--', ...
        'Color', [0 0 0], ...
        'LineWidth', 1.3, ...
        'HandleVisibility', 'off');

    text( ...
        ax, ...
        0.98, ...
        0.96, ...
        sprintf(['Mean = %.3f (solid)\n' ...
                 'Median = %.3f (dashed)'], ...
                 mean_value, median_value), ...
        'Units', 'normalized', ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'top', ...
        'FontSize', 10, ...
        'Interpreter', 'none');
end

function x_display = center_value_to_display_position( ...
        x_value, display_left, display_right, ...
        overflow_limit, overflow_center)
% Map a mean/median value to its visible x position.

    if ~isempty(overflow_limit) && ...
            ~isempty(overflow_center) && ...
            x_value > overflow_limit

        x_display = overflow_center;
        return;
    end

    x_display = min(max(x_value, display_left), display_right);
end

function fig = plot_pattern_component_analysis( ...
        Zp, Zc, PI, ...
        is_pattern, is_component, is_unclassified, ...
        z_threshold, bar_width, group_name, visibility)
% Plot Zp versus Zc and the PI probability distribution.
%
% Classification boundaries are shown in the scatter but are deliberately
% excluded from the legend. The PI panel contains no reference lines.

    valid_z = isfinite(Zp) & isfinite(Zc);
    valid_pi = isfinite(PI);

    all_z = [Zp(valid_z); Zc(valid_z)];

    if isempty(all_z)
        z_limits = [-1, 4];
    else
        z_lo = min(-1, floor(min(all_z) - 0.5));
        z_hi = max(4, ceil(max(all_z) + 0.5));

        if z_hi <= z_lo
            z_hi = z_lo + 1;
        end

        z_limits = [z_lo, z_hi];
    end

    fig = figure( ...
        'Color', 'w', ...
        'Visible', visibility, ...
        'Position', [100 180 1150 500]);

    tl = tiledlayout( ...
        fig, ...
        1, 2, ...
        'TileSpacing', 'compact', ...
        'Padding', 'compact');

    %% Zp-Zc scatter
    ax1 = nexttile(tl, 1);
    hold(ax1, 'on');

    scatter( ...
        ax1, ...
        Zc(is_unclassified), ...
        Zp(is_unclassified), ...
        42, ...
        'o', ...
        'MarkerFaceColor', 'none', ...
        'MarkerEdgeColor', [0.25 0.25 0.25], ...
        'LineWidth', 1, ...
        'DisplayName', 'Unclassified');

    scatter( ...
        ax1, ...
        Zc(is_component), ...
        Zp(is_component), ...
        42, ...
        'o', ...
        'MarkerFaceColor', [0.55 0.55 0.55], ...
        'MarkerEdgeColor', [0 0 0], ...
        'LineWidth', 0.8, ...
        'DisplayName', 'Component');

    scatter( ...
        ax1, ...
        Zc(is_pattern), ...
        Zp(is_pattern), ...
        42, ...
        'o', ...
        'MarkerFaceColor', [0 0 0], ...
        'MarkerEdgeColor', [0 0 0], ...
        'DisplayName', 'Pattern');

    plot_z_classification_boundaries( ...
        ax1, ...
        z_limits, ...
        z_threshold);

    xlim(ax1, z_limits);
    ylim(ax1, z_limits);
    axis(ax1, 'square');

    xlabel(ax1, 'Component correlation (Z_c)');
    ylabel(ax1, 'Pattern correlation (Z_p)');

    title( ...
        ax1, ...
        sprintf( ...
        'Pattern/component classification, n = %d', ...
        sum(valid_z)));

    legend(ax1, 'Location', 'best');
    box(ax1, 'off');

    %% PI distribution
    ax2 = nexttile(tl, 2);

    PI_valid = PI(valid_pi);

    if isempty(PI_valid)
        pi_limit = 2;
    else
        pi_limit = max( ...
            2, ...
            ceil(max(abs(PI_valid)) + 0.5));
    end

    pi_edges = linspace( ...
        -pi_limit, ...
        pi_limit, ...
        13);

    plot_probability_bars( ...
        ax2, ...
        PI_valid, ...
        pi_edges, ...
        bar_width);

    xlim(ax2, [-pi_limit, pi_limit]);

    xlabel(ax2, 'Pattern index (Z_p - Z_c)');
    ylabel(ax2, 'Proportion of cells');

    title( ...
        ax2, ...
        sprintf( ...
        'PI distribution, n = %d', ...
        numel(PI_valid)));

    box(ax2, 'off');

    title( ...
        tl, ...
        sprintf( ...
        '%s plaid pattern/component analysis', ...
        group_name), ...
        'Interpreter', 'none');
end

function plot_probability_bars( ...
        ax, values, bin_edges, bar_width)
% Draw a probability histogram using bar so adjacent bins have visible gaps.

    values = double(values(:));
    values = values(isfinite(values));

    bin_edges = double(bin_edges(:)');

    if numel(bin_edges) < 2 || ...
            any(~isfinite(bin_edges)) || ...
            any(diff(bin_edges) <= 0)
        error('bin_edges must be a strictly increasing finite vector.');
    end

    counts = histcounts(values, bin_edges);

    if isempty(values)
        probability = zeros(size(counts));
    else
        probability = counts / numel(values);
    end

    centers = ...
        (bin_edges(1:end-1) + bin_edges(2:end)) / 2;

    bar( ...
        ax, ...
        centers, ...
        probability, ...
        bar_width, ...
        'FaceColor', [0.55 0.55 0.55], ...
        'EdgeColor', [0 0 0], ...
        'LineWidth', 0.8);
end

function plot_z_classification_boundaries( ...
        ax, z_limits, threshold)
% Draw the conventional piecewise Z-threshold classification boundaries.
%
% Pattern region requires:
%   Zp > threshold and Zp - Zc > threshold
%
% Component region requires:
%   Zc > threshold and Zc - Zp > threshold
%
% Boundary lines are not included in the legend.

    lo = z_limits(1);
    hi = z_limits(2);

    line_args = { ...
        'LineStyle', '--', ...
        'Color', [0 0 0], ...
        'LineWidth', 1, ...
        'HandleVisibility', 'off'};

    % Pattern boundary:
    % horizontal for Zc <= 0, diagonal for Zc >= 0.
    if lo < 0 && ...
            threshold >= lo && ...
            threshold <= hi

        plot( ...
            ax, ...
            [lo, min(0, hi)], ...
            [threshold, threshold], ...
            line_args{:});
    end

    x_start = max(0, lo);
    x_end = min(hi, hi - threshold);

    if x_end > x_start

        x = linspace( ...
            x_start, ...
            x_end, ...
            200);

        plot( ...
            ax, ...
            x, ...
            x + threshold, ...
            line_args{:});
    end

    % Component boundary:
    % vertical for Zp <= 0, diagonal for Zp >= 0.
    if lo < 0 && ...
            threshold >= lo && ...
            threshold <= hi

        plot( ...
            ax, ...
            [threshold, threshold], ...
            [lo, min(0, hi)], ...
            line_args{:});
    end

    x_start = max(threshold, lo);
    x_end = hi;

    if x_end > x_start

        x = linspace( ...
            x_start, ...
            x_end, ...
            200);

        y = x - threshold;

        keep = ...
            y >= lo & ...
            y <= hi;

        plot( ...
            ax, ...
            x(keep), ...
            y(keep), ...
            line_args{:});
    end
end

function save_figure_pair(fig, png_file, fig_file, save_png, save_fig, close_after_save)
% Handle each output independently, including display-only figures.

    if save_fig
        savefig(fig, fig_file);
    end
    if save_png
        print(fig, png_file, '-dpng', '-r300');
    end
    if close_after_save
        close(fig);
    end
end

function local_ids = get_model_local_ids_for_plot_local(result)
% Keep target-model positions, including gaps for units absent from GPL.
% Do not use used_neuron_index: that field numbers the retained GPL rows.

    required = {'target_unit_index', 'target_unit_ids', 'used_unit_ids'};
    for k = 1:numel(required)
        if ~isfield(result, required{k})
            error('GPL result is missing the ID mapping field %s.', required{k});
        end
    end
    local_ids = double(result.target_unit_index(:));
    target_ids = double(result.target_unit_ids(:));
    used_ids = double(result.used_unit_ids(:));
    nUnit = size(result.grating.mean_fr, 1);

    if numel(local_ids) ~= nUnit || numel(used_ids) ~= nUnit || ...
            any(~isfinite(local_ids)) || ...
            any(local_ids ~= round(local_ids)) || ...
            any(local_ids < 1 | local_ids > numel(target_ids)) || ...
            numel(unique(local_ids)) ~= numel(local_ids)
        error('Invalid target-unit mapping for model-local tuning IDs.');
    end
    if ~isequal(target_ids(local_ids), used_ids)
        error('Target-unit and GPL-unit identities do not match the stored mapping.');
    end
end

function labels = make_tuning_panel_labels_local(local_ids, DI, OSI, PI, kind)
% Labels remain aligned to tuning-matrix rows, independent of panel order.

    local_ids = local_ids(:);
    DI = DI(:);
    OSI = OSI(:);
    PI = PI(:);
    nUnit = numel(local_ids);
    if any([numel(DI), numel(OSI), numel(PI)] ~= nUnit)
        error('The number of indices does not match the number of tuning rows.');
    end
    labels = cell(nUnit, 1);
    for u = 1:nUnit
        if strcmp(kind, 'grating')
            labels{u} = sprintf('ID %d\nDI=%.3f  OSI=%.3f', ...
                local_ids(u), DI(u), OSI(u));
        elseif strcmp(kind, 'plaid')
            labels{u} = sprintf('ID %d\nPI=%.3f', local_ids(u), PI(u));
        else
            error('Unknown tuning kind: %s', kind);
        end
    end
end

function [mean_fr, err_fr] = get_tuning_display_local(tuning, error_method, sponsub)
% Select matching means and error bands. No index or MAT data are changed.

    if sponsub
        mean_field = 'sponsub_mean_fr';
        if strcmpi(error_method, 'SD')
            error_field = 'sponsub_sd_fr';
        else
            error_field = 'sponsub_sem_fr';
        end
        if ~isfield(tuning, mean_field) || ~isfield(tuning, error_field)
            error('Baseline-subtracted tuning or its error band is missing.');
        end
        mean_fr = tuning.(mean_field);
        err_fr = tuning.(error_field);
    else
        mean_fr = tuning.mean_fr;
        err_fr = select_error_matrix(tuning, error_method);
    end
    if isempty(mean_fr) || ~isequal(size(mean_fr), size(err_fr))
        error('The selected tuning mean and error-band sizes are invalid.');
    end
end

function tag = make_osi_range_tag_local(osi_range)
% Keep range information in selected-grid filenames using portable text.

    lower_tag = sprintf('%.15g', osi_range(1));
    upper_tag = sprintf('%.15g', osi_range(2));
    tag = [lower_tag '_to_' upper_tag];
    tag = strrep(tag, '.', 'p');
    tag = strrep(tag, '-', 'm');
    tag = strrep(tag, '+', 'p');
end
