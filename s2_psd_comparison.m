% =========================================================================
% s2_psd_comparison.m
%
% Computes and plots power spectral density (PSD) for each subject at
% three preprocessing stages, enabling visual comparison of how each
% pipeline affects the frequency spectrum:
%
%   Stage A — 04_reref : post-average-reference, pre-cleaning (raw)
%   Stage B — 06_ica   : ICA + ICLabel artifact removal
%   Stage C — 99_gedai : GEDAI artifact removal
%
% PSD is estimated using Welch's method (pwelch) over 0.5-40 Hz.
% The alpha band (8-12 Hz) is highlighted with a shaded region.
%
% OUTPUT : one .png figure per subject → figures/psd/
%
% WHAT TO LOOK FOR
%   Broadband reduction above ~30 Hz  — EMG / muscle artifact removed
%   Reduction below ~2 Hz             — slow drift / ocular artifact removed
%   Alpha peak (~10 Hz) preserved     — both pipelines should leave the
%                                       alpha peak intact; attenuation
%                                       relative to Stage A suggests
%                                       over-aggressive cleaning
%   Stage B and C closely tracking    — expected if both pipelines are
%                                       performing well; divergence in the
%                                       alpha band warrants investigation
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
fig_dir   = fullfile(repo_root, 'figures', 'psd');

subject_ids = {'sub-001', 'sub-002'};

stage_raw   = '04_reref';
stage_ica   = '06_ica';
stage_gedai = '99_gedai';

% -------------------------------------------------------------------------
% PSD PARAMETERS
% -------------------------------------------------------------------------
freq_range  = [0.5, 40];  % Hz — matches pipeline bandpass
alpha_band  = [8,   12];  % Hz — alpha band highlight
window_s    = 2;          % Welch window length in seconds
overlap_pct = 50;         % Welch window overlap in percent

col_raw   = [0.6, 0.6, 0.6];  % grey
col_ica   = [0.2, 0.5, 0.9];  % blue
col_gedai = [0.9, 0.3, 0.2];  % red

% -------------------------------------------------------------------------
% SETUP
% -------------------------------------------------------------------------
if ~isfolder(fig_dir), mkdir(fig_dir); end

% -------------------------------------------------------------------------
% MAIN LOOP
% -------------------------------------------------------------------------
for s = 1:numel(subject_ids)

    sub = subject_ids{s};
    fprintf('\n[%d/%d] PSD comparison — %s\n', s, numel(subject_ids), sub);

    dir_raw   = fullfile(root_dir, sub, stage_raw);
    dir_ica   = fullfile(root_dir, sub, stage_ica);
    dir_gedai = fullfile(root_dir, sub, stage_gedai);

    f_raw   = find_set(dir_raw,   sub, stage_raw);
    f_ica   = find_set(dir_ica,   sub, stage_ica);
    f_gedai = find_set(dir_gedai, sub, stage_gedai);

    if isempty(f_raw) || isempty(f_ica) || isempty(f_gedai)
        fprintf('  One or more stage files missing — skipping %s.\n', sub);
        continue
    end

    EEG_raw   = pop_loadset('filename', f_raw,   'filepath', dir_raw);
    EEG_ica   = pop_loadset('filename', f_ica,   'filepath', dir_ica);
    EEG_gedai = pop_loadset('filename', f_gedai, 'filepath', dir_gedai);

    fs           = EEG_raw.srate;
    win_samp     = round(window_s * fs);
    overlap_samp = round(win_samp * overlap_pct / 100);
    nfft         = max(256, 2^nextpow2(win_samp));

    [psd_raw,   f_axis] = compute_mean_psd(EEG_raw.data,   fs, win_samp, overlap_samp, nfft);
    [psd_ica,   ~]      = compute_mean_psd(EEG_ica.data,   fs, win_samp, overlap_samp, nfft);
    [psd_gedai, ~]      = compute_mean_psd(EEG_gedai.data, fs, win_samp, overlap_samp, nfft);

    freq_idx = f_axis >= freq_range(1) & f_axis <= freq_range(2);
    f_plot   = f_axis(freq_idx);

    psd_raw_db   = 10 * log10(psd_raw(freq_idx));
    psd_ica_db   = 10 * log10(psd_ica(freq_idx));
    psd_gedai_db = 10 * log10(psd_gedai(freq_idx));

    fig = figure('Visible', 'off', 'Position', [100 100 820 500]);

    y_lo = min([psd_raw_db; psd_ica_db; psd_gedai_db]) - 2;
    y_hi = max([psd_raw_db; psd_ica_db; psd_gedai_db]) + 2;
    alpha_mask = f_plot >= alpha_band(1) & f_plot <= alpha_band(2);
    fill([f_plot(alpha_mask); flipud(f_plot(alpha_mask))], ...
         [repmat(y_lo, sum(alpha_mask), 1); repmat(y_hi, sum(alpha_mask), 1)], ...
         [1 1 0.6], 'FaceAlpha', 0.4, 'EdgeColor', 'none');
    hold on;

    plot(f_plot, psd_raw_db,   '-', 'Color', col_raw,   'LineWidth', 1.5, ...
        'DisplayName', 'Raw (04\_reref)');
    plot(f_plot, psd_ica_db,   '-', 'Color', col_ica,   'LineWidth', 1.8, ...
        'DisplayName', 'ICA (06\_ica)');
    plot(f_plot, psd_gedai_db, '-', 'Color', col_gedai, 'LineWidth', 1.8, ...
        'DisplayName', 'GEDAI (99\_gedai)');

    text(mean(alpha_band), y_hi - 0.8, '\alpha  (8-12 Hz)', ...
        'HorizontalAlignment', 'center', 'FontSize', 9, 'Color', [0.5 0.4 0]);

    xlabel('Frequency (Hz)', 'FontSize', 12);
    ylabel('Power (dB/Hz)',   'FontSize', 12);
    title(sprintf('PSD Comparison — %s', strrep(sub, '-', '-')), ...
        'FontSize', 13, 'FontWeight', 'bold');
    legend('Location', 'northeast', 'FontSize', 10);
    xlim(freq_range);
    ylim([y_lo, y_hi]);
    grid on; box on;
    set(gca, 'FontSize', 11);

    fig_path = fullfile(fig_dir, [sub '_psd_comparison.png']);
    exportgraphics(fig, fig_path, 'Resolution', 200);
    close(fig);
    fprintf('  Saved: %s\n', fig_path);

    clear EEG_raw EEG_ica EEG_gedai;

end

fprintf('\nDone. Figures saved to:\n  %s\n', fig_dir);


% =========================================================================
% LOCAL HELPERS
% =========================================================================

function [mean_psd, f_axis] = compute_mean_psd(data, fs, win_samp, overlap_samp, nfft)
% Compute Welch PSD per channel and return the channel-averaged spectrum.
% data     : [nChan x nTime] continuous EEG
% mean_psd : [nFreq x 1] power averaged across channels (linear scale)
% f_axis   : [nFreq x 1] frequency vector in Hz
    nChan = size(data, 1);
    [psd_ch1, f_axis] = pwelch(data(1,:)', win_samp, overlap_samp, nfft, fs);
    psd_all = zeros(length(psd_ch1), nChan);
    psd_all(:,1) = psd_ch1;
    for ch = 2:nChan
        psd_all(:,ch) = pwelch(data(ch,:)', win_samp, overlap_samp, nfft, fs);
    end
    mean_psd = mean(psd_all, 2);
end


function fname = find_set(folder, sub, stage)
% Return the name of the first .set file found in folder.
% Warns if multiple .set files are present; returns empty if none found.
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