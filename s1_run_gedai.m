% =========================================================================
% s1_run_gedai.m
%
% Runs GEDAI (Generalized Eigenvalue De-Artifacting Instrument) denoising
% on continuous EEG data as a replacement for steps 10-11 of a standard
% ICA-based preprocessing pipeline (bad channel rejection + ICA/ICLabel).
%
% INPUT  : .set file in data/<sub>/04_reref/
%           Post-average-reference, continuous EEG with channel locations
%           already assigned.
% OUTPUT : GEDAI-cleaned .set written to data/<sub>/99_gedai/
%          Run log appended to data/gedai_run_log.txt
%
% DEPENDENCIES
%   MATLAB, EEGLAB (https://eeglab.org)
%   GEDAI v1.6 plugin (https://github.com/neurotuning/GEDAI-master)
%
% REFERENCES
%   Ros et al. (2025). Return of the GEDAI: Unsupervised EEG Denoising
%   based on Leadfield Filtering. bioRxiv. doi:10.1101/2025.10.04.680449
% =========================================================================

clear; clc;
eeglab nogui;

% -------------------------------------------------------------------------
% PATHS — derived automatically from script location
% -------------------------------------------------------------------------
repo_root = fileparts(mfilename('fullpath'));
root_dir  = fullfile(repo_root, 'data');

% -------------------------------------------------------------------------
% SUBJECT LIST
% To process all subjects automatically:
%   listing     = dir(fullfile(root_dir, 'sub-*'));
%   subject_ids = {listing([listing.isdir]).name};
% -------------------------------------------------------------------------
subject_ids = {'sub-001', 'sub-002'};

% -------------------------------------------------------------------------
% GEDAI PARAMETERS
% Verified against GEDAI.m v1.6. Positional argument order:
%   GEDAI(EEG, artifact_threshold_type, epoch_size_in_cycles,
%         lowcut_frequency, ref_matrix_type, parallel,
%         visualize_artifacts, ENOVA_threshold, signal_type,
%         visualize_manifold)
% -------------------------------------------------------------------------
gedai_threshold     = 'auto';        % denoising strength: 'auto', 'auto+', 'auto-'
gedai_epoch_cycles  = 12;            % epoch size in wave cycles (default = 12)
gedai_lowcut_hz     = 0.5;           % internal high-pass cut-off in Hz
gedai_leadfield     = 'precomputed'; % 'precomputed' (standard 10-5 labels)
                                     % or 'interpolated' (XYZ coordinates)
gedai_parallel      = false;         % parallel processing — requires PCT licence
gedai_viz_artifacts = false;         % ASR artifact visualisation — off for batch
gedai_enova_thresh  = 0.9;           % ENOVA threshold for epoch rejection (0-1)
                                     % epochs where noise variance > this fraction
                                     % of total variance are removed. [] = disabled.
gedai_viz_manifold  = false;         % SENSAI manifold visualisation — off for batch

% -------------------------------------------------------------------------
% LOG FILE
% -------------------------------------------------------------------------
log_file = fullfile(root_dir, 'gedai_run_log.txt');
fid = fopen(log_file, 'a');
fprintf(fid, '\n=== GEDAI run started: %s ===\n', datetime("now"));
fprintf(fid, '%-12s | %-8s | %-10s | %-10s | %-8s | Notes\n', ...
    'Subject', 'SENSAI', 'mean_ENOVA', 'n_rejected', 'Runtime_s');
fprintf(fid, '%s\n', repmat('-', 1, 65));

% -------------------------------------------------------------------------
% MAIN LOOP
% -------------------------------------------------------------------------
for s = 1:numel(subject_ids)

    sub = subject_ids{s};
    fprintf('\n[%d/%d] Processing %s ...\n', s, numel(subject_ids), sub);

    input_dir  = fullfile(root_dir, sub, '04_reref');
    output_dir = fullfile(root_dir, sub, '99_gedai');

    if ~isfolder(input_dir)
        warning('04_reref folder not found for %s — skipping.', sub);
        fprintf(fid, '%-12s | SKIPPED (04_reref not found)\n', sub);
        continue
    end

    if ~isfolder(output_dir), mkdir(output_dir); end

    % Find the .set file in 04_reref
    set_listing = dir(fullfile(input_dir, '*.set'));
    if isempty(set_listing)
        warning('No .set file found in %s — skipping.', input_dir);
        fprintf(fid, '%-12s | SKIPPED (no .set in 04_reref)\n', sub);
        continue
    end
    if numel(set_listing) > 1
        warning('%s: multiple .set files in 04_reref — using first: %s', ...
            sub, set_listing(1).name);
    end

    fname_in  = set_listing(1).name;
    fname_out = strrep(fname_in, '_reref', '_gedai');
    if strcmp(fname_in, fname_out)
        [~, stem, ext] = fileparts(fname_in);
        fname_out = [stem '_gedai' ext];
    end

    % Load
    EEG = pop_loadset('filename', fname_in, 'filepath', input_dir);
    EEG = eeg_checkset(EEG);

    fprintf('  Loaded: %s  (%d channels, %.1f s @ %d Hz)\n', ...
        fname_in, EEG.nbchan, EEG.xmax, EEG.srate);

    if isempty(EEG.chanlocs) || ~isfield(EEG.chanlocs, 'labels') || ...
            isempty(EEG.chanlocs(1).labels)
        error('Channel locations missing for %s. Assign them before running GEDAI.', sub);
    end

    % Run GEDAI
    % Full output signature (9 outputs):
    %   [EEGclean, EEGartifacts, SENSAI_score, SENSAI_score_per_band,
    %    artifact_threshold_per_band, mean_ENOVA, ENOVA_per_epoch,
    %    com, ENOVA_per_band]
    t_start = tic;
    try
        [EEG_clean, ~, sensai, ~, ~, mean_enova, ~, com, ~] = GEDAI( ...
            EEG, ...
            gedai_threshold, ...      % arg 1: denoising strength
            gedai_epoch_cycles, ...   % arg 2: epoch size in wave cycles
            gedai_lowcut_hz, ...      % arg 3: internal high-pass cut-off (Hz)
            gedai_leadfield, ...      % arg 4: leadfield type
            gedai_parallel, ...       % arg 5: parallel processing flag
            gedai_viz_artifacts, ...  % arg 6: ASR visualisation flag
            gedai_enova_thresh, ...   % arg 7: ENOVA epoch rejection threshold
            'eeg', ...                % arg 8: signal type
            gedai_viz_manifold);      % arg 9: SENSAI manifold visualisation flag
    catch ME
        warning('GEDAI failed for %s:\n  %s', sub, ME.message);
        fprintf(fid, '%-12s | FAILED: %s\n', sub, ME.message);
        for k = 1:length(ME.stack)
            fprintf('  at %s (line %d)\n', ME.stack(k).name, ME.stack(k).line);
        end
        continue
    end
    runtime = toc(t_start);

    % Extract epoch rejection metrics from EEG.etc.GEDAI
    % Available fields: SENSAI_score, SENSAI_score_per_band,
    % artifact_threshold_per_band, mean_ENOVA, ENOVA_per_epoch,
    % epochs_rejected, total_epochs, percentage_rejected, samples_to_keep
    n_rejected   = NaN;
    pct_rejected = NaN;
    if isfield(EEG_clean, 'etc') && isfield(EEG_clean.etc, 'GEDAI')
        g = EEG_clean.etc.GEDAI;
        if isfield(g, 'epochs_rejected'),     n_rejected   = g.epochs_rejected;   end
        if isfield(g, 'percentage_rejected'), pct_rejected = g.percentage_rejected; end
    end

    % Save
    EEG_clean = pop_saveset(EEG_clean, 'filename', fname_out, 'filepath', output_dir);

    fprintf('  SENSAI: %.4f | ENOVA: %.4f | Epochs rejected: %d (%.1f%%) | %.1f s\n', ...
        sensai, mean_enova, n_rejected, pct_rejected, runtime);
    fprintf('  Saved: %s\n', fullfile(output_dir, fname_out));

    fprintf(fid, '%-12s | %-8.4f | %-10.4f | %-10d | %-8.1f | OK\n', ...
        sub, sensai, mean_enova, n_rejected, runtime);

    clear EEG EEG_clean;

end

fprintf(fid, '\n=== GEDAI run complete: %s ===\n', datetime("now"));
fclose(fid);
fprintf('\nAll subjects processed.\nLog written to: %s\n', log_file);