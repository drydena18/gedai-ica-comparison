% =========================================================================
% s4_cross_pipeline_corr.m
%
% Quantifies channel-wise agreement between two cleaned EEG pipelines:
%   ICA + ICLabel (06_ica) vs. GEDAI (99_gedai)
%
% Because no ground-truth clean EEG exists, Pearson correlation between
% the two cleaned timeseries is used as a measure of PIPELINE AGREEMENT,
% not data quality. High r indicates the two methods converged on the same
% signal; low r indicates divergence that should be investigated.
%
% CRITICAL — time alignment:
% GEDAI physically removes rejected epochs from its output, producing a
% shorter recording than the ICA pipeline. The mask stored in
% EEG.etc.GEDAI.samples_to_keep is applied to the ICA data so both
% signals represent exactly the same moments in time before correlating.
%
% PART A : Load both cleaned recordings, align in time and channel space,
%          and save to corr_mats/corr_data_<sub>.mat
% PART B : Load .mat files, compute per-channel and global Pearson r,
%          and produce two figures per subject:
%            1. Scalp topography of per-channel r values
%            2. Bar chart of per-channel r with global r reference line
%
% OUTPUT
%   Part A : corr_mats/corr_data_<sub>.mat
%   Part B : figures/corr/<sub>_corr_topoplot.png
%             figures/corr/<sub>_corr_bar.png
%
% INTERPRETATION
%   High r (near 1) at a channel — both pipelines produced the same signal
%   Low r at frontal/temporal    — expected; pipelines handle ocular/muscle
%                                  artifact differently
%   Low r at occipital/parietal  — warrants inspection; one pipeline may be
%                                  attenuating neural signal in that region
%
% DEPENDENCIES
%   MATLAB, EEGLAB (https://eeglab.org)
% =========================================================================

clear; clc;
eeglab nogui;

% -------------------------------------------------------------------------
% PATHS
% -------------------------------------------------------------------------
repo_root = fileparts(mfilename('fullpath'));
root_dir  = fullfile(repo_root, 'data');
mat_dir   = fullfile(repo_root, 'corr_mats');
fig_dir   = fullfile(repo_root, 'figures', 'corr');

subject_ids = {'sub-001', 'sub-002'};

stage_ica   = '06_ica';
stage_gedai = '99_gedai';

run_part_A = true;
run_part_B = true;

low_r_thresh = 0.85;  % channels below this r value are flagged in output

% -------------------------------------------------------------------------
% SETUP
% -------------------------------------------------------------------------
if ~isfolder(mat_dir), mkdir(mat_dir); end
if ~isfolder(fig_dir), mkdir(fig_dir); end

% =========================================================================
% PART A — Align and save paired cleaned data
% =========================================================================
if run_part_A

    fprintf('\n=== PART A: Aligning and saving data pairs ===\n');

    for s = 1:numel(subject_ids)

        sub = subject_ids{s};
        fprintf('\n[%d/%d] %s\n', s, numel(subject_ids), sub);

        dir_ica   = fullfile(root_dir, sub, stage_ica);
        dir_gedai = fullfile(root_dir, sub, stage_gedai);

        fname_ica   = find_set(dir_ica,   sub, stage_ica);
        fname_gedai = find_set(dir_gedai, sub, stage_gedai);

        if isempty(fname_ica) || isempty(fname_gedai)
            fprintf('  Missing files — skipping Part A for %s.\n', sub);
            continue
        end

        EEG_ica   = pop_loadset('filename', fname_ica,   'filepath', dir_ica);
        EEG_gedai = pop_loadset('filename', fname_gedai, 'filepath', dir_gedai);

        if EEG_ica.srate ~= EEG_gedai.srate
            error('%s: sampling rate mismatch (ICA=%d Hz, GEDAI=%d Hz).', ...
                sub, EEG_ica.srate, EEG_gedai.srate);
        end
        fs = EEG_ica.srate;

        % --- Align channel sets ---
        ica_labels   = {EEG_ica.chanlocs.labels};
        gedai_labels = {EEG_gedai.chanlocs.labels};
        [shared_labels, idx_ica, idx_gedai] = intersect(ica_labels, gedai_labels, 'stable');

        n_dropped = numel(ica_labels) - numel(shared_labels);
        if n_dropped > 0
            fprintf('  Warning: %d channel(s) not shared — using %d shared.\n', ...
                n_dropped, numel(shared_labels));
        end

        % --- Align time windows using GEDAI epoch mask ---
        % EEG.etc.GEDAI.samples_to_keep is a logical vector indicating which
        % samples GEDAI retained after epoch rejection. Applying it to the ICA
        % data ensures both recordings represent the same time points.
        n_ica_full = size(EEG_ica.data, 2);

        if isfield(EEG_gedai, 'etc') && isfield(EEG_gedai.etc, 'GEDAI') && ...
                isfield(EEG_gedai.etc.GEDAI, 'samples_to_keep')

            mask = EEG_gedai.etc.GEDAI.samples_to_keep;
            if numel(mask) > n_ica_full, mask = mask(1:n_ica_full); end

            n_kept = sum(mask);
            fprintf('  Epoch mask applied: %d/%d samples retained (%.1f%%).\n', ...
                n_kept, numel(mask), 100*n_kept/numel(mask));

            eeg_ica   = EEG_ica.data(idx_ica, mask);
            eeg_gedai = EEG_gedai.data(idx_gedai, :);

            n_ica_m = size(eeg_ica,   2);
            n_ged_m = size(eeg_gedai, 2);
            if n_ica_m ~= n_ged_m
                n_use = min(n_ica_m, n_ged_m);
                fprintf('  Residual mismatch after masking (%d vs %d) — trimming to %d.\n', ...
                    n_ica_m, n_ged_m, n_use);
                eeg_ica   = eeg_ica(:,   1:n_use);
                eeg_gedai = eeg_gedai(:, 1:n_use);
            end

        else
            warning('%s: samples_to_keep not found — falling back to front-truncation.', sub);
            n_use     = min(n_ica_full, size(EEG_gedai.data, 2));
            eeg_ica   = EEG_ica.data(idx_ica,     1:n_use);
            eeg_gedai = EEG_gedai.data(idx_gedai, 1:n_use);
        end

        chanlocs = EEG_ica.chanlocs(idx_ica);

        mat_path = fullfile(mat_dir, ['corr_data_' sub '.mat']);
        save(mat_path, 'eeg_ica', 'eeg_gedai', 'fs', 'chanlocs', 'shared_labels', '-v7.3');
        fprintf('  Saved: %s\n', mat_path);

        clear EEG_ica EEG_gedai;

    end

end


% =========================================================================
% PART B — Compute and visualise per-channel Pearson correlation
% =========================================================================
if run_part_B

    fprintf('\n=== PART B: Computing and visualising correlation ===\n');

    for s = 1:numel(subject_ids)

        sub    = subject_ids{s};
        mat_in = fullfile(mat_dir, ['corr_data_' sub '.mat']);

        if ~isfile(mat_in)
            warning('No .mat file for %s — skipping Part B.', sub);
            continue
        end

        fprintf('\n[%d/%d] %s\n', s, numel(subject_ids), sub);
        load(mat_in, 'eeg_ica', 'eeg_gedai', 'chanlocs', 'shared_labels');

        nChan = size(eeg_ica, 1);

        % Per-channel Pearson r
        r_per_channel = zeros(nChan, 1);
        for ch = 1:nChan
            cc = corrcoef(eeg_ica(ch,:)', eeg_gedai(ch,:)');
            r_per_channel(ch) = cc(1,2);
        end

        % Global r (all channels and time points flattened)
        cc_global = corrcoef(eeg_ica(:), eeg_gedai(:));
        r_global  = cc_global(1,2);

        % Console summary
        [r_min, min_idx] = min(r_per_channel);
        [r_max, max_idx] = max(r_per_channel);
        fprintf('  Mean r  : %.4f\n',   mean(r_per_channel));
        fprintf('  Min  r  : %.4f  (%s)\n', r_min, shared_labels{min_idx});
        fprintf('  Max  r  : %.4f  (%s)\n', r_max, shared_labels{max_idx});
        fprintf('  Global r: %.4f\n',   r_global);

        low_ch = find(r_per_channel < low_r_thresh);
        if ~isempty(low_ch)
            fprintf('  Channels below r=%.2f:\n', low_r_thresh);
            for lc = low_ch'
                fprintf('    %-6s  r = %.4f\n', shared_labels{lc}, r_per_channel(lc));
            end
        else
            fprintf('  All channels above r=%.2f.\n', low_r_thresh);
        end

        % -----------------------------------------------------------------
        % Figure 1 — Scalp topography of per-channel r
        % -----------------------------------------------------------------
        fig1 = figure('Visible', 'off', 'Position', [100 100 500 500]);

        topoplot(r_per_channel, chanlocs, ...
            'electrodes', 'on', ...
            'numcontour', 4, ...
            'maplimits',  [max(0, min(r_per_channel) - 0.05), 1], ...
            'colormap',   flipud(hot(256)));

        cb = colorbar;
        cb.Label.String = 'Pearson r  (ICA vs. GEDAI)';
        cb.FontSize = 10;

        title(sprintf('Pipeline Agreement — Per-Channel r\n%s  |  Global r = %.4f', ...
            sub, r_global), 'FontSize', 11, 'FontWeight', 'bold');

        fig1_path = fullfile(fig_dir, [sub '_corr_topoplot.png']);
        exportgraphics(fig1, fig1_path, 'Resolution', 200);
        close(fig1);
        fprintf('  Saved topoplot : %s\n', fig1_path);

        % -----------------------------------------------------------------
        % Figure 2 — Bar chart of per-channel r + global r reference line
        % -----------------------------------------------------------------
        fig2 = figure('Visible', 'off', ...
            'Position', [100 100 max(700, nChan * 14) 420]);

        bar_colours = repmat([0.3 0.5 0.8], nChan, 1);
        bar_colours(low_ch, :) = repmat([0.85 0.2 0.2], numel(low_ch), 1);

        hold on;
        for ch = 1:nChan
            bar(ch, r_per_channel(ch), 'FaceColor', bar_colours(ch,:), 'EdgeColor', 'none');
        end

        yline(r_global, 'r--', 'LineWidth', 1.8, ...
            'Label', sprintf('Global r = %.4f', r_global), ...
            'LabelHorizontalAlignment', 'left', 'FontSize', 9);
        yline(low_r_thresh, 'k:', 'LineWidth', 1.2, ...
            'Label', sprintf('Threshold  %.2f', low_r_thresh), ...
            'LabelHorizontalAlignment', 'right', 'FontSize', 9);

        ylim([max(0, min(r_per_channel) - 0.05), 1.02]);
        xlim([0, nChan + 1]);

        if nChan <= 64
            xticks(1:nChan);
            xticklabels(shared_labels);
            xtickangle(45);
            set(gca, 'FontSize', 8);
        else
            xlabel('Channel index', 'FontSize', 11);
        end

        ylabel('Pearson r', 'FontSize', 11);
        title(sprintf('Per-Channel Pipeline Agreement — %s', sub), ...
            'FontSize', 12, 'FontWeight', 'bold');
        grid on; box off;

        fig2_path = fullfile(fig_dir, [sub '_corr_bar.png']);
        exportgraphics(fig2, fig2_path, 'Resolution', 200);
        close(fig2);
        fprintf('  Saved bar chart: %s\n', fig2_path);

    end

end

fprintf('\nCross-pipeline correlation complete.\n');
fprintf('Figures : %s\n', fig_dir);
fprintf('Data    : %s\n', mat_dir);


% =========================================================================
% LOCAL HELPER
% =========================================================================

function fname = find_set(folder, sub, stage)
% Return the name of the first .set file found in folder.
    fname = '';
    if ~isfolder(folder)
        warning('Folder not found: %s/%s', sub, stage);
        return
    end
    listing = dir(fullfile(folder, '*.set'));
    if isempty(listing)
        warning('No .set file in %s/%s', sub, stage);
        return
    end
    if numel(listing) > 1
        warning('%s/%s: multiple .set files — using first: %s', sub, stage, listing(1).name);
    end
    fname = listing(1).name;
end