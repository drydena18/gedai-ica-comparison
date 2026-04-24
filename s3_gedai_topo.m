% =========================================================================
% s3_gedai_topo.m
%
% Visualises the signal removed by GEDAI for each subject as a scalp
% topography of per-channel RMS (root mean square) energy.
%
% The removed signal is computed as:
%   removed = pre_GEDAI - post_GEDAI
%
% Because GEDAI physically deletes rejected epochs from its output,
% the pre- and post-GEDAI recordings differ in length. The mask stored
% in EEG.etc.GEDAI.samples_to_keep is applied to the pre-GEDAI data
% before computing the difference, ensuring both signals represent
% the same time points.
%
% INTERPRETATION
%   Frontal-dominant topography  — ocular / blink artifact removed
%   Bilateral temporal           — muscle (EMG) artifact removed
%   Diffuse / global             — broadband noise or bad channel leakage
%   Posterior / occipital        — possible neural signal removed; warrants
%                                  inspection, particularly in the alpha band
%
% OUTPUT : one .png figure per subject → figures/gedai_topo/
%
% DEPENDENCIES
%   MATLAB, EEGLAB (https://eeglab.org)
%   GEDAI v1.6 plugin (https://github.com/neurotuning/GEDAI-master)
% =========================================================================

clear; clc;
eeglab nogui;

% -------------------------------------------------------------------------
% PATHS
% -------------------------------------------------------------------------
repo_root = fileparts(mfilename('fullpath'));
root_dir  = fullfile(repo_root, 'data');
fig_dir   = fullfile(repo_root, 'figures', 'gedai_topo');

subject_ids = {'sub-001', 'sub-002'};

stage_pre   = '04_reref';
stage_gedai = '99_gedai';

% -------------------------------------------------------------------------
% SETUP
% -------------------------------------------------------------------------
if ~isfolder(fig_dir), mkdir(fig_dir); end

% -------------------------------------------------------------------------
% MAIN LOOP
% -------------------------------------------------------------------------
for s = 1:numel(subject_ids)

    sub = subject_ids{s};
    fprintf('\n[%d/%d] Removed-signal topography — %s\n', s, numel(subject_ids), sub);

    dir_pre   = fullfile(root_dir, sub, stage_pre);
    dir_gedai = fullfile(root_dir, sub, stage_gedai);

    fname_pre   = find_set(dir_pre,   sub, stage_pre);
    fname_gedai = find_set(dir_gedai, sub, stage_gedai);

    if isempty(fname_pre) || isempty(fname_gedai)
        fprintf('  Missing files — skipping %s.\n', sub);
        continue
    end

    EEG_pre  = pop_loadset('filename', fname_pre,   'filepath', dir_pre);
    EEG_post = pop_loadset('filename', fname_gedai, 'filepath', dir_gedai);

    % --- Align channel sets ---
    pre_labels  = {EEG_pre.chanlocs.labels};
    post_labels = {EEG_post.chanlocs.labels};
    [~, idx_pre, idx_post] = intersect(pre_labels, post_labels, 'stable');

    if numel(idx_pre) < numel(pre_labels)
        fprintf('  Channel mismatch: %d shared of %d — using shared set.\n', ...
            numel(idx_pre), numel(pre_labels));
    end

    % --- Apply GEDAI epoch mask to pre-GEDAI data ---
    % EEG.etc.GEDAI.samples_to_keep is a logical vector over the original
    % timeline indicating which samples GEDAI retained after epoch rejection.
    % Applying it to the pre-GEDAI data aligns both recordings in time before
    % computing the difference signal.
    n_pre = size(EEG_pre.data, 2);

    if isfield(EEG_post, 'etc') && isfield(EEG_post.etc, 'GEDAI') && ...
            isfield(EEG_post.etc.GEDAI, 'samples_to_keep')

        mask = EEG_post.etc.GEDAI.samples_to_keep;
        if numel(mask) > n_pre, mask = mask(1:n_pre); end

        pre_masked  = EEG_pre.data(idx_pre,   mask);
        post_masked = EEG_post.data(idx_post, :);

        n_use = min(size(pre_masked, 2), size(post_masked, 2));
        pre_masked  = pre_masked(:,  1:n_use);
        post_masked = post_masked(:, 1:n_use);

        fprintf('  Epoch mask applied: %d/%d samples retained (%.1f%%).\n', ...
            n_use, n_pre, 100*n_use/n_pre);

    else
        warning('%s: samples_to_keep not found — falling back to front-truncation.', sub);
        n_use       = min(n_pre, size(EEG_post.data, 2));
        pre_masked  = EEG_pre.data(idx_pre,   1:n_use);
        post_masked = EEG_post.data(idx_post, 1:n_use);
    end

    % --- Compute removed signal and per-channel RMS ---
    removed_signal = pre_masked - post_masked;
    channel_rms    = sqrt(mean(removed_signal .^ 2, 2));  % [nChan x 1] µV

    % --- Print GEDAI diagnostics ---
    if isfield(EEG_post, 'etc') && isfield(EEG_post.etc, 'GEDAI')
        g = EEG_post.etc.GEDAI;
        fprintf('  SENSAI: %.2f | Mean ENOVA: %.1f%% | Epochs rejected: %d/%d (%.1f%%)\n', ...
            g.SENSAI_score, g.mean_ENOVA*100, ...
            g.epochs_rejected, g.total_epochs, g.percentage_rejected);
    end

    % --- Scalp topography of RMS energy in removed signal ---
    fig = figure('Visible', 'off', 'Position', [100 100 500 520]);

    topoplot(channel_rms, EEG_pre.chanlocs(idx_pre), ...
        'electrodes', 'on', ...
        'numcontour', 4, ...
        'maplimits',  'maxmin', ...
        'colormap',   'hot');

    cb = colorbar;
    cb.Label.String = 'RMS of removed signal (\muV)';
    cb.FontSize = 10;

    title(sprintf('GEDAI Removed Signal — RMS per Channel\n%s', sub), ...
        'FontSize', 12, 'FontWeight', 'bold');

    fig_path = fullfile(fig_dir, [sub '_gedai_removed_topo.png']);
    exportgraphics(fig, fig_path, 'Resolution', 200);
    close(fig);
    fprintf('  Saved: %s\n', fig_path);

    clear EEG_pre EEG_post;

end

fprintf('\nDone. Figures saved to:\n  %s\n', fig_dir);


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