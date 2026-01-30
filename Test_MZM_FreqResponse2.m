%% Replicate_Literature_Figures.m
% =========================================================================
% VALIDATION SCRIPT: REPLICATING KEY FIGURES FROM LITERATURE
% =========================================================================
% This script uses the physical models in your library to reproduce specific
% experimental trends reported in the provided papers.
% =========================================================================

clc; clear; close all;

% Global Simulation Settings
Fs = 200e9;                 % 200 GS/s for high freq resolution
N_samples = 8192;           % Enough samples for good FFT resolution
f_axis = (0:N_samples/2) * (Fs/N_samples);
f_ghz = f_axis / 1e9;
impulse_in = zeros(1, N_samples);
impulse_in(10) = 1;         % Impulse excitation

%% ------------------------------------------------------------------------
% REPLICATION 1: Li et al. (2004) - Velocity Mismatch
% Target: Replicate the roll-off trends seen in Fig. 3 and Fig. 4.
% Theory: Equation (15) in Li et al. 
% Physics: Bandwidth is limited by the walk-off between RF and Optical waves.
% ------------------------------------------------------------------------

% Define MZM parameters based on Li et al. Section III
mzm_li = struct();
mzm_li.L_active = 0.016;    % 16 mm electrode (from Li et al. Section III)
mzm_li.c = 299792458;
mzm_li.n_opt = 3.4;         % Optical index (GaAs/InP typical)
% Li et al. mentions n_rf is often mismatched.
% Let's simulate three cases of n_rf to show the impact on BW.

% Case A: Matched (Ideal)
mzm_li.n_rf = 3.4; mzm_li.rf_loss_db_per_cm_at_ghz = 0;
H_Li_Matched = calculate_mzm_eo_response(f_axis, mzm_li, Fs);

% Case B: Mismatched (Typical Coplanar line on GaAs, approx n_rf ~ 2.65)
% "microwave phase velocity index n_mu was approximately 2.65" (Li, pg 1791)
mzm_li.n_rf = 2.65; 
H_Li_Mismatched = calculate_mzm_eo_response(f_axis, mzm_li, Fs);

% Case C: Lossy (Adding Skin Effect Loss)
mzm_li.rf_loss_db_per_cm_at_ghz = 0.5;
H_Li_Lossy = calculate_mzm_eo_response(f_axis, mzm_li, Fs);

%% ------------------------------------------------------------------------
% REPLICATION 2: Talkhooncheh et al. (2023) - MOSCAP EOBW
% Target: Replicate Fig. 5 (EOBW of 170um vs 450um segments).
% Theory: Bogatin Ch. 3 (Impedance) & Talkhooncheh Section III.D.
% Physics: The driver (50 Ohm) drives a large MOSCAP capacitor. 
% This forms a low-pass RC filter.
% ------------------------------------------------------------------------

amp_params.Z_out_ohm = 50; % Standard driver output impedance

% Parameters extracted from Talkhooncheh Section III.C:
% "estimated parasitic capacitances of 415 fF (LSB) and 1.1 pF (MSB)"
% "segments with effective lengths of 170 and 450 um"

% Segment 1: LSB (170 um, ~415 fF)
moscap_lsb.Z_in_ohm = 1e9; % DC Block
moscap_lsb.C_in_pF = 0.415;
v_lsb = apply_driver_mzm_interaction(impulse_in, Fs, amp_params, moscap_lsb);
H_Talk_LSB = abs(fft(v_lsb)); H_Talk_LSB = H_Talk_LSB(1:length(f_axis));

% Segment 2: MSB (450 um, ~1.1 pF)
moscap_msb.Z_in_ohm = 1e9; 
moscap_msb.C_in_pF = 1.1;
v_msb = apply_driver_mzm_interaction(impulse_in, Fs, amp_params, moscap_msb);
H_Talk_MSB = abs(fft(v_msb)); H_Talk_MSB = H_Talk_MSB(1:length(f_axis));

% Normalize to DC
H_Talk_LSB = H_Talk_LSB / H_Talk_LSB(1);
H_Talk_MSB = H_Talk_MSB / H_Talk_MSB(1);

%% ------------------------------------------------------------------------
% REPLICATION 3: Luis et al. (2015) - Crosstalk Transfer Function (XTTF)
% Target: Replicate Fig. 1 (XTTF vs Frequency*Skew).
% Theory: Luis et al. Eq (9).
% Physics: Distributed crosstalk sums constructively or destructively 
% depending on the phase relationship (skew) along the line, creating a sinc shape.
% ------------------------------------------------------------------------

path_params = struct();
path_params.xtalk_rad_strength = 0.1; 
path_params.xtalk_rad_hf_amp_ratio = 0; % Pure distributed coupling
path_params.xtalk_rad_phase_seed = 0;
path_params.xtalk_gb_strength = 0;      % Turn off Ground Bounce to isolate XTTF
path_params.xtalk_next_strength = 0;

% We need a broadband signal to see the full transfer function
rng(1);
v_white = randn(2, N_samples);

% Case A: Low Skew (10 ps)
path_params.delays_samples = [0, round(10e-12 * Fs)];
v_xtalk_low_skew = apply_hybrid_xtalk_advanced3(v_white, Fs, path_params);
noise_low_skew = v_xtalk_low_skew(1,:) - v_white(1,:);
XTTF_low = abs(fft(noise_low_skew)); XTTF_low = XTTF_low(1:length(f_axis));

% Case B: High Skew (100 ps) - Expect nulls at 1/Skew = 10GHz, 20GHz...
path_params.delays_samples = [0, round(100e-12 * Fs)];
v_xtalk_high_skew = apply_hybrid_xtalk_advanced3(v_white, Fs, path_params);
noise_high_skew = v_xtalk_high_skew(1,:) - v_white(1,:);
XTTF_high = abs(fft(noise_high_skew)); XTTF_high = XTTF_high(1:length(f_axis));

% Smooth data for plotting clarity (since we used random noise)
XTTF_low = smooth(XTTF_low, 100);
XTTF_high = smooth(XTTF_high, 100);

%% ------------------------------------------------------------------------
% PLOTTING
% ------------------------------------------------------------------------
figure('Units', 'normalized', 'Position', [0.1, 0.2, 0.8, 0.5], 'Color', 'w');

% --- PLOT 1: Li et al. (Velocity Mismatch) ---
subplot(1, 3, 1);
plot(f_ghz, 20*log10(abs(H_Li_Matched)), 'k', 'LineWidth', 2); hold on;
plot(f_ghz, 20*log10(abs(H_Li_Mismatched)), 'r--', 'LineWidth', 2);
plot(f_ghz, 20*log10(abs(H_Li_Lossy)), 'b-.', 'LineWidth', 1.5);
yline(-3, 'k:');
xlim([0 40]); ylim([-10 1]);
xlabel('Frequency (GHz)'); ylabel('Response (dB)');
title({'Replication: Li et al. (2004)'; 'Effect of Velocity Mismatch'});
legend('Matched (n_{rf}=n_{opt})', 'Li Expt. (n_{rf}=2.65)', 'Mismatched + Loss', 'Location', 'SouthWest');
grid on; set(gca, 'FontSize', 12);

% --- PLOT 2: Talkhooncheh et al. (RC Limit) ---
subplot(1, 3, 2);
plot(f_ghz, 20*log10(H_Talk_LSB), 'Color', [0, 0.5, 0], 'LineWidth', 2); hold on;
plot(f_ghz, 20*log10(H_Talk_MSB), 'Color', [0.8, 0, 0.8], 'LineWidth', 2);
yline(-3, 'k:');
xlim([0 40]); ylim([-10 1]);
xlabel('Frequency (GHz)'); ylabel('S21 (dB)');
title({'Replication: Talkhooncheh et al. (2023)'; 'MOSCAP RC Bandwidth Limit'});
legend('LSB (170\mum, 415fF)', 'MSB (450\mum, 1.1pF)', 'Location', 'SouthWest');
grid on; set(gca, 'FontSize', 12);

% --- PLOT 3: Luis et al. (XTTF Sinc) ---
subplot(1, 3, 3);
% Normalize for display
plot(f_ghz, 20*log10(XTTF_low/max(XTTF_low)), 'b', 'LineWidth', 2); hold on;
plot(f_ghz, 20*log10(XTTF_high/max(XTTF_high)), 'r', 'LineWidth', 2);
xlim([0 40]); ylim([-30 5]);
xlabel('Frequency (GHz)'); ylabel('Crosstalk Power (dB)');
title({'Replication: Luis et al. (2015)'; 'XT Transfer Function vs Skew'});
legend('Low Skew (10ps)', 'High Skew (100ps)', 'Location', 'NorthEast');
grid on; set(gca, 'FontSize', 12);