%% Test_Literature_Validation.m
% =========================================================================
% VALIDATION SCRIPT FOR OPTICAL SIMULATION PHYSICS
% =========================================================================
% This script isolates specific physical modules from the main simulation
% to reproduce trends and figures found in the provided literature.
%
% REFERENCES:
% 1. Li et al. (2004): Analysis of segmented traveling-wave optical modulators.
% 2. Talkhooncheh et al. (2023): A 100-Gb/s PAM4 Optical Transmitter...
% 3. Luis et al. (2015): Time and Modulation Frequency Dependence of Crosstalk.
% 4. Bogatin: Signal and Power Integrity - Simplified.
% =========================================================================

clc; clear; close all;

% --- Global Simulation Parameters ---
Fs = 200e9;             % 200 GS/s sampling for high resolution
N_samples = 4096;       % Number of samples
f_axis = (0:N_samples/2) * (Fs/N_samples); % Frequency axis (Hz)
t_axis = (0:N_samples-1) / Fs;             % Time axis (s)

%% TEST 1: VELOCITY MATCHING (Li et al. 2004)
% Objective: Reproduce bandwidth roll-off due to velocity mismatch.
% Li et al. Eq (15) and Alferness (1984) show that E/O response depends 
% on the difference between n_rf and n_opt.

fprintf('Test 1: Validating MZM Velocity Mismatch (Li et al.)...\n');

mzm_params = struct();
mzm_params.L_active = 0.005; % 5 mm electrode
mzm_params.c = 299792458;
mzm_params.n_opt = 2.2;      % Typical optical index

% Case A: Perfect Velocity Matching (Ideal)
mzm_params.n_rf = 2.2; 
mzm_params.rf_loss_db_per_cm_at_ghz = 0; % Remove loss to isolate velocity effect
H_matched = calculate_mzm_eo_response(f_axis, mzm_params, Fs);

% Case B: Moderate Mismatch (Typical GaAs/InP without slow-wave structure)
mzm_params.n_rf = 2.6; 
H_mismatch = calculate_mzm_eo_response(f_axis, mzm_params, Fs);

% Case C: Severe Mismatch
mzm_params.n_rf = 3.5; 
H_severe = calculate_mzm_eo_response(f_axis, mzm_params, Fs);

%% TEST 2: DRIVER LOADING & MOSCAP LIMITS (Talkhooncheh et al. 2023)
% Objective: Show EOBW limitation due to capacitive loading.
% Talkhooncheh Fig 5 shows S21 roll-off due to high capacitance of MOSCAPs.
% Bogatin Ch 8 describes this as a low-pass RC filter formed by Source Z and Load C.

fprintf('Test 2: Validating Electrical Driver Loading (Talkhooncheh/Bogatin)...\n');

% Create a wideband stimulus (Impulse)
v_in_impulse = zeros(1, N_samples);
v_in_impulse(10) = 1; 

% Driver Parameters
amp_params.Z_out_ohm = 50; % Standard Driver Impedance

% Case A: Low Capacitance (e.g., standard depletion PN)
mzm_cap_low.Z_in_ohm = 1e6; % High DC impedance
mzm_cap_low.C_in_pF = 0.05; % 50 fF

% Case B: High Capacitance (MOSCAP Accumulation Mode)
% Talkhooncheh notes MOSCAPs are highly capacitive (e.g., >500 fF)
mzm_cap_high.Z_in_ohm = 1e6;
mzm_cap_high.C_in_pF = 1.0; % 1 pF

% Apply Interaction Model
v_out_low = apply_driver_mzm_interaction(v_in_impulse, Fs, amp_params, mzm_cap_low);
v_out_high = apply_driver_mzm_interaction(v_in_impulse, Fs, amp_params, mzm_cap_high);

% Calculate Frequency Response
H_elec_low = abs(fft(v_out_low));
H_elec_high = abs(fft(v_out_high));
H_elec_low = H_elec_low(1:length(f_axis));
H_elec_high = H_elec_high(1:length(f_axis));

%% TEST 3: CROSSTALK vs SKEW (Luis et al. 2015)
% Objective: Demonstrate frequency-dependent FEXT (Far-End Crosstalk).
% Luis et al. show that distributed crosstalk is not constant but shaped by
% the relative delay (skew) between cores/lines, forming notches (sinc-like).

fprintf('Test 3: Validating Distributed Crosstalk Physics (Luis et al.)...\n');

% Setup Path Parameters
path_params = struct();
path_params.xtalk_rad_strength = 0.1; % Strong coupling for visibility
path_params.xtalk_rad_hf_amp_ratio = 0.0; % Force pure radiative model
path_params.xtalk_rad_phase_seed = 1;
path_params.xtalk_gb_strength = 0; % Disable Ground Bounce for this test
path_params.xtalk_next_strength = 0; % Disable NEXT for this test

% Input: White Noise to probe all frequencies
rng(42);
v_agg = randn(2, N_samples); 

% Case A: Zero Skew (Matched Velocities)
% Bogatin Ch 10 states FEXT cancels if velocities match.
path_params.delays_samples = [0, 0]; 
v_out_matched = apply_hybrid_xtalk_advanced3(v_agg, Fs, path_params);
xtalk_matched = v_out_matched(1,:) - v_agg(1,:); % Isolate noise on victim

% Case B: High Skew (Mismatched Velocities)
% Luis et al. show this creates frequency ripples.
skew_ps = 50; 
skew_samples = round(skew_ps * 1e-12 * Fs);
path_params.delays_samples = [0, skew_samples]; 
v_out_skewed = apply_hybrid_xtalk_advanced3(v_agg, Fs, path_params);
xtalk_skewed = v_out_skewed(1,:) - v_agg(1,:);

% Calculate Spectrum
X_matched = abs(fft(xtalk_matched));
X_skewed = abs(fft(xtalk_skewed));
X_matched = X_matched(1:length(f_axis));
X_skewed = X_skewed(1:length(f_axis));

%% VISUALIZATION
fprintf('Generating Comparison Plots...\n');

figure('Name', 'Literature Validation', 'Color', 'w', 'Position', [100, 100, 1200, 400]);

% --- Plot 1: MZM Velocity Mismatch ---
subplot(1, 3, 1);
plot(f_axis/1e9, 20*log10(abs(H_matched)), 'k', 'LineWidth', 2); hold on;
plot(f_axis/1e9, 20*log10(abs(H_mismatch)), 'b--', 'LineWidth', 1.5);
plot(f_axis/1e9, 20*log10(abs(H_severe)), 'r-.', 'LineWidth', 1.5);
grid on; xlim([0 50]); ylim([-10 0.5]);
xlabel('Frequency (GHz)'); ylabel('E/O Response (dB)');
title('MZM Velocity Mismatch');
legend('Matched (n_{rf}=n_{opt})', 'Moderate (n_{rf}=2.6)', 'Severe (n_{rf}=3.5)', 'Location', 'SouthWest');
subtitle('Validation: Li et al. (2004)');

% --- Plot 2: Electrical Loading ---
subplot(1, 3, 2);
% Normalize to DC
norm_low = H_elec_low / H_elec_low(1);
norm_high = H_elec_high / H_elec_high(1);
plot(f_axis/1e9, 20*log10(norm_low), 'g', 'LineWidth', 2); hold on;
plot(f_axis/1e9, 20*log10(norm_high), 'm', 'LineWidth', 2);
yline(-3, 'k--');
grid on; xlim([0 50]); ylim([-10 1]);
xlabel('Frequency (GHz)'); ylabel('S21 Magnitude (dB)');
title('Driver-Load Interaction');
legend('Low Cap (50fF)', 'MOSCAP (1pF)', '3dB BW Limit', 'Location', 'SouthWest');
subtitle('Validation: Talkhooncheh et al. (2023)');

% --- Plot 3: Crosstalk vs Frequency ---
subplot(1, 3, 3);
% Smooth data for visibility
smooth_matched = smooth(20*log10(X_matched), 50);
smooth_skewed = smooth(20*log10(X_skewed), 50);
plot(f_axis/1e9, smooth_matched, 'k', 'LineWidth', 1.5); hold on;
plot(f_axis/1e9, smooth_skewed, 'r', 'LineWidth', 1.5);
grid on; xlim([0 50]); 
xlabel('Frequency (GHz)'); ylabel('Crosstalk Magnitude (dB)');
title('FEXT Frequency Response');
legend('Zero Skew (Matched)', 'High Skew (50ps)', 'Location', 'SouthEast');
subtitle('Validation: Luis et al. (2015)');