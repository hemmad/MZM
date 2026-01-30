%% Main_Validation_Literature.m
% Validates the optical simulation framework against specific figures
% from the provided literature (Li et al., Talkhooncheh et al., Luis et al.)
%
% This script isolates Stages 5 and 6 of the main pipeline to verify physics.

clc; clear; close all;

%% ========================================================================
% TEST CASE 1: Li et al. (2004) - "Analysis of segmented TW optical modulators"
% Target: Figure 3(b) - Calculated frequency response.
% Physics: Velocity Mismatch (Walk-off) between RF and Optical waves.
% =========================================================================
fprintf('Running Test 1: Li et al. (2004) Velocity Mismatch...\n');

% Setup Parameters based on Li et al. GaAs MZM
Fs = 100e9; % 100 GHz sampling for simulation
freq_axis = linspace(0, 40e9, 100); % Plot up to 40 GHz

mzm_params_li = struct();
mzm_params_li.L_active = 16e-3;      % 16 mm electrode (from Paper Sec III)
mzm_params_li.c = 299792458;
% Li et al. Page 1791: n_mu (RF) ~ 2.65, n_o (Optical) ~ 3.6
mzm_params_li.n_rf = 2.65;           
mzm_params_li.n_opt = 3.6;           
% RF Loss: Paper mentions 0.006 f^1/2 mm^-1. 
% At 40 GHz: 0.006 * sqrt(40) ~ 0.038 Np/mm ~ 3.3 dB/cm
mzm_params_li.rf_loss_db_per_cm_at_ghz = 0.5; % Adjusted for standard model
mzm_params_li.rf_loss_ref_freq = 1e9;

% Calculate Response
H_eo = calculate_mzm_eo_response(freq_axis, mzm_params_li, Fs);
H_eo_db = 20*log10(abs(H_eo));

% Plotting
figure('Name', 'Validation: Li et al. (2004)', 'Color', 'w');
plot(freq_axis/1e9, H_eo_db, 'b-', 'LineWidth', 2);
grid on;
title('Reproduction of Li et al. (2004) Fig 3(b): MZM E/O Response');
xlabel('Frequency (GHz)');
ylabel('E/O Response (dBe)');
legend(sprintf('L = %.1f mm, \\Delta n = %.2f', mzm_params_li.L_active*1e3, ...
    abs(mzm_params_li.n_rf - mzm_params_li.n_opt)));
axis([0 40 -12 0]);
fprintf('   -> Test 1 Complete. Observe the roll-off due to velocity mismatch.\n\n');


%% ========================================================================
% TEST CASE 2: Talkhooncheh et al. (2023) - "A 100-Gb/s PAM4 OTX..."
% Target: Figure 5 - Measured EOBW of MOSCAP segments.
% Physics: RC Time Constant limitation of MOSCAP segments driven by 50 Ohm.
% =========================================================================
fprintf('Running Test 2: Talkhooncheh et al. (2023) RC Limitation...\n');

% Setup Parameters based on Talkhooncheh et al. Sec III.D
% Segment lengths: 170um and 450um
% Capacitances: ~415 fF (LSB) and ~1.1 pF (MSB)
% Driver Z_out: 50 Ohm (Probes)

% Define LSB Segment (Short, Low C)
mzm_lsb.Z_in_ohm = 1e6; % MOSCAP is essentially capacitive (High R_dc)
mzm_lsb.C_in_pF = 0.415; % 415 fF
amp_lsb.Z_out_ohm = 50;  % 50 Ohm driver/probe

% Define MSB Segment (Long, High C)
mzm_msb.Z_in_ohm = 1e6;
mzm_msb.C_in_pF = 1.1;   % 1.1 pF
amp_msb.Z_out_ohm = 50;

% Generate Impulse to test frequency response of the interaction
N_samples = 4096;
Fs_moscap = 200e9;
impulse = zeros(1, N_samples);
impulse(10) = 1; % Impulse excitation
f_ax = (0:N_samples/2) * (Fs_moscap/N_samples);

% Apply Interaction Model
v_lsb_out = apply_driver_mzm_interaction(impulse, Fs_moscap, amp_lsb, mzm_lsb);
v_msb_out = apply_driver_mzm_interaction(impulse, Fs_moscap, amp_msb, mzm_msb);

% Compute Frequency Response
H_lsb = abs(fft(v_lsb_out));
H_msb = abs(fft(v_msb_out));
H_lsb = H_lsb(1:length(f_ax)); % One-sided
H_msb = H_msb(1:length(f_ax));

H_lsb_db = 20*log10(H_lsb / H_lsb(1));
H_msb_db = 20*log10(H_msb / H_msb(1));

% Plotting
figure('Name', 'Validation: Talkhooncheh et al. (2023)', 'Color', 'w');
plot(f_ax/1e9, H_lsb_db, 'r-', 'LineWidth', 2, 'DisplayName', 'LSB (170 \mum, 415 fF)');
hold on;
plot(f_ax/1e9, H_msb_db, 'b-', 'LineWidth', 2, 'DisplayName', 'MSB (450 \mum, 1.1 pF)');
yline(-3, 'k--', '3dB Cutoff');
grid on;
title('Reproduction of Talkhooncheh (2023) Fig 5: MOSCAP RC Bandwidth');
xlabel('Frequency (GHz)');
ylabel('Normalized Response (dB)');
xlim([0 50]); ylim([-10 1]);
legend('Location', 'southwest');

% Calculate 3dB BW
bw_lsb = f_ax(find(H_lsb_db < -3, 1)) / 1e9;
bw_msb = f_ax(find(H_msb_db < -3, 1)) / 1e9;
fprintf('   -> LSB 3dB BW: %.2f GHz (Paper approx 24 GHz)\n', bw_lsb);
fprintf('   -> MSB 3dB BW: %.2f GHz (Paper approx 14 GHz)\n', bw_msb);
fprintf('   -> Test 2 Complete.\n\n');


%% ========================================================================
% TEST CASE 3: Luis et al. (2015) - "Crosstalk in Homogeneous Multi-Core Fibers"
% Target: Equation 12 / Figure 1 logic.
% Physics: XTTF (Crosstalk Transfer Function) dependence on Skew (Walk-off).
% =========================================================================
fprintf('Running Test 3: Luis et al. (2015) Crosstalk vs Skew...\n');

% Luis et al. Eq 12 states normalized XTTF depends on sinc(w * Skew / 2).
% This means crosstalk dips when the skew equals multiples of the bit period.

Fs_xt = 100e9;
N_samp = 2048;
f_vec = (0:N_samp/2) * (Fs_xt/N_samp);

% Setup two paths: Aggressor and Victim
% We will sweep the DELAY (Skew) between them and measure crosstalk power
% at a specific high frequency, or sweep frequency for specific delays.

% Case A: Fixed high frequency (e.g., 20 GHz), Sweep Skew
target_freq = 20e9; 
skews_ps = linspace(0, 200, 50); % 0 to 200 ps skew
xt_power_db = zeros(size(skews_ps));

path_params = struct();
path_params.xtalk_rad_strength = 0.1; % Arbitrary coupling coeff
path_params.xtalk_rad_hf_amp_ratio = 0.0; % Pure delay effect
path_params.xtalk_rad_phase_seed = 1;

% Generate a single tone at target_freq
t = (0:N_samp-1)/Fs_xt;
sig_in = sin(2*pi*target_freq*t);

for i = 1:length(skews_ps)
    % Create inputs: Path 2 is aggressor, Path 1 is victim (0 input)
    % We act manually here to simulate the skew that 'apply_hybrid_xtalk' uses
    
    skew_samples = round((skews_ps(i)*1e-12) * Fs_xt);
    path_params.delays_samples = [0, skew_samples]; 
    
    v_in = zeros(2, N_samp);
    v_in(2, :) = sig_in; % Aggressor on ch 2
    
    % Apply Crosstalk Model
    v_out = apply_hybrid_xtalk_advanced3(v_in, Fs_xt, path_params);
    
    % Measure power on Victim (Ch 1)
    xt_power_db(i) = 10*log10(mean(v_out(1,:).^2));
end

% Normalize for plotting
xt_power_db = xt_power_db - max(xt_power_db);

% Plotting
figure('Name', 'Validation: Luis et al. (2015)', 'Color', 'w');
plot(skews_ps, xt_power_db, 'k-', 'LineWidth', 2);
grid on;
title('Reproduction of Luis et al. Physics: XTTF vs Skew (@ 20 GHz)');
subtitle('Validates Sinc-like behavior of distributed crosstalk');
xlabel('Skew between cores (ps)');
ylabel('Normalized Crosstalk Power (dB)');

% Theoretical Nulls check
% Nulls should appear when f * skew = integer (1, 2, 3...)
% For 20 GHz, period is 50ps. Nulls at 50ps, 100ps, 150ps...
xline([50 100 150 200], 'r--', 'Theoretical Nulls');
legend('Simulated XTTF', 'Theory (1/f)');
fprintf('   -> Test 3 Complete. Nulls should align with 1/f periods.\n');