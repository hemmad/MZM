% =========================================================================
% recreate_abraham2016_fig5_with_myMZM.m
%
% Recreates the "bandwidth vs electrode length" style of Abraham et al. (2016) Fig. 5
% using YOUR MZM electrical/E-O frequency response code (calculate_mzm_eo_response).
%
% Requirements (from your code corpus):
%   - define_mzm_params()
%   - calculate_mzm_eo_response(f_axis, mzm_params, Fs)
%
% Place this script in the same folder as your combined code functions
% (or add that folder to path).
% =========================================================================
clc; clear; close all;

% -----------------------------
% Frequency grid for BW search
% -----------------------------
Fs = 400e9;                % just sets the frequency grid; not a "sampling" here
Nf = 2^15;                 % frequency resolution
f_axis = [0:Nf/2, -(Nf/2-1):-1] * (Fs/Nf);   % FFT-ordered, two-sided
f_pos  = f_axis(f_axis >= 0);

% -----------------------------
% Length sweep (match Fig. 5 style)
% Abraham discusses sub-mm to few-mm lengths; include <0.5 mm and up to ~6 mm.
% -----------------------------
L_mm = linspace(0.2, 6.0, 20);      % electrode length in mm (symbols)
BW_GHz = zeros(size(L_mm));         % extracted 3-dB BW in GHz

% -----------------------------
% Base MZM params from your code, then override with Abraham-like conditions
% -----------------------------
mzm0 = define_mzm_params();  % your defaults
% Enforce single-segment so "electrode length" maps 1:1 to active length.
mzm0.N_seg = 1;
mzm0.pol_seg = 1;

% ---- Abraham Fig. 5 context (bias |V|=2.4 V) is not directly used in your current H_eo.
% If you later add bias-dependent Cjunction/Raccess, you can pass them via mzm_params.
Vbias_abs = 2.4; %#ok<NASGU>

% ---- Tune these three to match Abraham's curve shape:
% RF loss at reference frequency (controls length-dependent roll-off)
mzm0.rf_loss_db_per_cm_at_ghz = 0.5;  % you may re-tune to match Abraham symbols
mzm0.rf_loss_ref_freq = 50e9;         % your reference frequency

% RF/optical indices (controls velocity mismatch term)
mzm0.n_opt = 2.2;
mzm0.n_rf  = 2.3;

% -----------------------------
% Sweep electrode length
% -----------------------------
for k = 1:numel(L_mm)
    L_m = L_mm(k) * 1e-3;

    mzm = mzm0;
    mzm.L_seg_lengths = L_m;     % single segment of length L_m

    % Your calculate_mzm_eo_response expects mzm_params.L_active in the snippet,
    % and/or uses sum(L_seg_lengths) in apply_mzm_traveling_wave.
    % Provide both robustly:
    mzm.L_active = L_m;

    % Compute your linear response
    H_eo = calculate_mzm_eo_response(f_axis, mzm, Fs);

    % 3-dB bandwidth extraction (replicate your helper logic)
    H_mag_db = 20*log10(abs(H_eo(f_axis>=0)));
    dc_gain_db = H_mag_db(1);
    target_db = dc_gain_db - 3;

    idx_3db = find(H_mag_db <= target_db & f_pos > 0, 1, 'first');
    if isempty(idx_3db)
        bw = f_pos(end);
    else
        bw = f_pos(idx_3db);
    end
    BW_GHz(k) = bw/1e9;
end

% -----------------------------
% Polynomial fit like Abraham (symbols + fitted line)
% -----------------------------
poly_order = 3; % Abraham shows a polynomial fit; order is not specified in-text
p = polyfit(L_mm, BW_GHz, poly_order);
L_fine = linspace(min(L_mm), max(L_mm), 400);
BW_fit = polyval(p, L_fine);

% -----------------------------
% Plot (Abraham Fig. 5 style)
% -----------------------------
figure('Name','Abraham 2016 Fig.5 recreation (using my MZM code)');
plot(L_mm, BW_GHz, 'o', 'LineWidth', 1.5); hold on;
plot(L_fine, BW_fit, '-', 'LineWidth', 1.5);
grid on;
xlabel('Electrode length l_{MZM} (mm)');
ylabel('3-dB modulation bandwidth (GHz)');
title('MZM electrical modulation bandwidth vs. electrode length (model-based)');
legend('Simulation (your model)', sprintf('Polynomial fit (order %d)', poly_order), 'Location','northeast');

% Print fit coefficients for record-keeping
fprintf('Polynomial coefficients (highest power first):\n');
disp(p);
