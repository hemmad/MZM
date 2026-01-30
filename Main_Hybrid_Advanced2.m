% =========================================================================
% Main Script - Advanced Hybrid Crosstalk Model with Full Visualization
% =========================================================================
clc; clear; close all; tic;

fprintf('Multi-Drive Segmented TW-MZM Simulation with Advanced Hybrid Crosstalk\n');

% =========================================================================
% Simulation Parameters
% =========================================================================
% --- System Parameters ---
M = 4; Rs = 64e9; SpS = 16; Fs = Rs * SpS; Nsym = 1024*4;

% --- MZM Parameters ---
mzm_params = define_mzm_params(); mzm_params.chirp_alpha = 0.5;
mzm_params.n_opt = 2.2; mzm_params.n_rf = 2.3;
mzm_params.rf_loss_db_per_cm_at_ghz = 0.5; mzm_params.rf_loss_ref_freq = 50e9;
mzm_params.Z_in_ohm = 55; mzm_params.C_in_pF = 0.05;

% --- DAC Parameters ---
dac_params.bits = 8; dac_params.bw = 60e9; dac_params.snr_db = 35;
dac_params.v_min = 0; dac_params.v_max = 1;

% --- Amplifier Parameters ---

amp_params.gain = 10.0; amp_params.nf_db = 3.0;
amp_params.nf_freq_vector = [0, 10e9, 20e9, 30e9, 40e9, 50e9, 60e9];
amp_params.nf_db_vector   = [3.0, 3.1, 3.2, 3.5, 4.0, 5.5, 7.0];
amp_params.enable_memory_effect = true; amp_params.memory_tau_sec = 10e-6;
amp_params.memory_strength = 0.15; amp_params.Z_out_ohm = 45;

Vppd_target = mzm_params.target_Vpi;    % inferred: your modeled Vpi is differential
amp_params.vout_max = 1.2;    % peak of Vdiff waveform

amp_params.saturation_model = 'hard';  % or keep 'soft' BUT then remove clamp; don't do both
amp_params.p1db_in = 1e6;              % effectively disables soft compression
amp_params.ip3_in  = 1e6;              % effectively disables IMD3 cubic

amp_params.enable_memory_effect = true;     % temporarily off
amp_params.enable_nonlinearity  = true;     % temporarily off
amp_params.nf_db = 3.0;                      % keep if you want



% --- Path Impairment Parameters ---
path_params.delays_max_frac_Tsym = 0.05; path_params.xtalk_rad_strength = 0.01;
path_params.xtalk_rad_hf_amp_ratio = 0.55; path_params.xtalk_rad_phase_seed = 12345;
path_params.xtalk_gb_strength = 0.05; path_params.xtalk_gb_resonance_freq_ghz = 4.5;
path_params.xtalk_gb_quality_factor = 2.0; path_params.xtalk_next_strength = 0.01;
path_params.emi_enable = true; path_params.emi_freq = 15e9;
path_params.emi_amplitude_frac_swing = 0.03;

% --- Channel Parameters ---
channel_params.fiber_length_km = 10; channel_params.fiber_loss_db_per_km = 0.2;
channel_params.edfa_gain_db = channel_params.fiber_length_km * channel_params.fiber_loss_db_per_km;
channel_params.edfa_nf_db = 5.0; channel_params.lambda_nm = 1550;

% --- Receiver Parameters ---
pd_params.responsivity = 0.9; pd_params.bw = 50e9; pd_params.R_load = 50;
pd_params.add_noise = true; pd_params.temp_k = 298;

% --- DSP Parameters ---
dsp_params.enable_xtalk_cancellation = true; dsp_params.cancellation_filter_length = 65;

% --- Equalizer Parameters ---
eq_params.use_eq = true; eq_params.type = 'Volterra';
eq_params.nTaps = 21; eq_params.mu = 5e-3; eq_params.nTaps_linear = 21;
eq_params.memory_depth_quadratic = 5; eq_params.mu_linear = 5e-3;
eq_params.mu_quadratic = 1e-3; eq_params.training_symbols = 2000;

% --- Plotting Control ---
plotting.enable_all = true; plotting.dac = true; plotting.amp = true;
plotting.path_impairments = true; plotting.mzm_out = true; plotting.channel = true;
plotting.pd_out = true; plotting.eq_out = true; plotting.constellation = true;
plotting.final_symbols = true; plotting.eye_measurements = true;
plotting.driver_mzm_interaction = true;

% =========================================================================
% 1. Generating Baseband Signal & 2. Pulse Shaping
% =========================================================================
fprintf('\n1. Generating Baseband Signal...\n');
Ts = 1/Fs; Tsym = 1/Rs;
rng('default'); bitsTx = randi([0, 1], Nsym, log2(M));
symbol_indices = bi2de(bitsTx, 'left-msb');
pam_levels_norm = linspace(0, 1, M);
symbTx_mapped_norm = pam_levels_norm(symbol_indices + 1)';
fprintf('2. Applying Pulse Shaping\n');
filt_tx = struct('shape', 'NRZ', 'rate', 1.0, 'roff', 0.635);
shaped_signal_norm_unipolar = real(linpulses(symbTx_mapped_norm, SpS, filt_tx));
min_s = min(shaped_signal_norm_unipolar); max_s = max(shaped_signal_norm_unipolar);
if max_s > min_s, shaped_signal_base_norm = (shaped_signal_norm_unipolar - min_s) / (max_s - min_s);
else, shaped_signal_base_norm = ones(size(shaped_signal_norm_unipolar)) * mean(pam_levels_norm); end

if plotting.enable_all && plotting.eye_measurements
    %figure('Name', 'Eye Diagram: Ideal Pulse-Shaped Signal');
    plotEyeDiagram(shaped_signal_base_norm, SpS, Tsym, 'Ideal Pulse-Shaped Signal', 'Normalized Amplitude');
end

% =========================================================================
% 3. Simulating DAC
% =========================================================================


fprintf('3. Simulating DAC...\n');
dac_input_signal = dac_params.v_min + shaped_signal_base_norm * (dac_params.v_max - dac_params.v_min);
[dac_output_signal, ~] = simulate_dac_stage(dac_input_signal, Fs, dac_params);

if plotting.enable_all && plotting.eye_measurements && plotting.dac
    %figure('Name', 'Eye Diagram: After DAC');
    plotEyeDiagram(dac_output_signal, SpS, Tsym, 'Signal After DAC', 'Voltage (V)');
end






% ---- Keep PAM4 unipolar in symbol domain, but form differential Vdiff drive ----
x = dac_output_signal;                         % after DAC stage (still unipolar-ish)

x0 = x - mean(x);                              % remove DC -> makes it bipolar around 0

% scale to desired achievable differential swing (Vppd = 2*vout_max if rails enabled)
if ~isempty(amp_params.vout_max)
    Vppd_fs = 2*amp_params.vout_max;
else
    Vppd_fs = mzm_params.target_Vpi;           % or any design Vppd you intend when rails absent
end

x_drive = x0 / max(abs(x0)) * (Vppd_fs/2);     % now centered and uses both rails
fprintf("Drive stats: mean=%.3g, min=%.3g, max=%.3g\n", mean(x_drive), min(x_drive), max(x_drive));

% feed amplifier with x_drive (Vdiff-domain)
primary_drive_signal = apply_amplifier_stage_advanced(x_drive, Fs, amp_params);



% =========================================================================
% 4. Simulating Driver Amplifier
% =========================================================================
fprintf('4. Simulating Driver Amplifier...\n');
%primary_drive_signal = apply_amplifier_stage_advanced(dac_output_signal, Fs, amp_params);



% ============================================================
% Gain calibration to hit Vppd target AT THE MZM INPUT
% (i.e., AFTER apply_driver_mzm_interaction)
% ============================================================
Vpp_target = 2*amp_params.vout_max;   % because vout_max is PEAK of Vdiff(t)
% If you prefer tying to Vpi: Vpp_target = min(mzm_params.target_Vpi, 2*amp_params.vout_max);

% --- Build ideal paths (no impairments) for calibration only ---
v_paths_cal = repmat(primary_drive_signal(:).', mzm_params.N_seg, 1);

% --- Apply only the driver–MZM interaction (the attenuating block) ---
v_mzm_cal = apply_driver_mzm_interaction(v_paths_cal, Fs, amp_params, mzm_params);

% --- Measure achieved Vpp at MZM input ---
v_test = v_mzm_cal(1,:);
Vpp_mzm = max(v_test) - min(v_test);

% --- Correct gain ---
gain_corr = Vpp_target / max(Vpp_mzm, eps);
amp_params.gain = amp_params.gain * gain_corr;

% --- Re-run amplifier ON THE SAME x_drive ---
primary_drive_signal = apply_amplifier_stage_advanced(x_drive, Fs, amp_params);

% (Optional sanity check)
v_paths_cal = repmat(primary_drive_signal(:).', mzm_params.N_seg, 1);
v_mzm_cal = apply_driver_mzm_interaction(v_paths_cal, Fs, amp_params, mzm_params);
fprintf("Vppd at MZM input after calibration = %.3f V (target %.3f V)\n", ...
        max(v_mzm_cal(1,:)) - min(v_mzm_cal(1,:)), Vpp_target);







if plotting.enable_all && plotting.eye_measurements && plotting.amp
    %figure('Name', 'Eye Diagram: After Driver Amplifier');
    plotEyeDiagram(primary_drive_signal, SpS, Tsym, 'Signal After Driver Amplifier', 'Voltage (V)');
    plot_amplifier_noise_spectrum(Fs, length(primary_drive_signal), amp_params);
end

% =========================================================================
% 5. Physical Path Simulation (Pre-comp, Delays, Crosstalk, Interaction)
% =========================================================================
fprintf('5. Simulating Physical Paths...\n');
N_seg = mzm_params.N_seg; V_swing_target = mzm_params.target_Vpi;
min_pre = min(primary_drive_signal); max_pre = max(primary_drive_signal);
if max_pre > min_pre, scaled_drive = (primary_drive_signal - min_pre) / (max_pre - min_pre) * V_swing_target;
else, scaled_drive = mean(pam_levels_norm) * V_swing_target; end
%v_paths_ideal = repmat(scaled_drive(:)', N_seg, 1);
v_paths_ideal = repmat(primary_drive_signal(:)', 4, 1);

rng(1); % for consistent delays
path_params.delays_samples = randi([0 round(path_params.delays_max_frac_Tsym*SpS)],1,N_seg);
path_params.delays_samples(1) = 0;

if dsp_params.enable_xtalk_cancellation
cancellation_filters = calculate_xtalk_cancellation_filters(path_params, amp_params, mzm_params, Fs, length(primary_drive_signal), N_seg, dsp_params.cancellation_filter_length);
    v_paths_before_impairments = apply_xtalk_cancellation(v_paths_ideal, cancellation_filters);
else
    v_paths_before_impairments = v_paths_ideal;
end

v_paths_delayed = zeros(size(v_paths_before_impairments));
for k=1:N_seg, v_paths_delayed(k,:) = [zeros(1, path_params.delays_samples(k)), v_paths_before_impairments(k, 1:end-path_params.delays_samples(k))]; end
v_paths_with_xtalk = apply_hybrid_xtalk_advanced3(v_paths_delayed, Fs, path_params);
v_paths = v_paths_with_xtalk;
if path_params.emi_enable
    N_samp = size(v_paths, 2);
    emi = path_params.emi_amplitude_frac_swing * V_swing_target * ...
        sin(2*pi*path_params.emi_freq*(0:N_samp-1)/Fs);    v_paths = v_paths + emi;
end
v_segments_at_mzm_input = apply_driver_mzm_interaction(v_paths, Fs, amp_params, mzm_params);
v_mzm = v_segments_at_mzm_input(1,:);
fprintf("Vppd at MZM input (seg1) = %.3f V\n", max(v_mzm)-min(v_mzm));
fprintf("Mean at MZM input (seg1) = %.3g V\n", mean(v_mzm));

v_segments_uni = v_segments_at_mzm_input;

if plotting.enable_all && plotting.eye_measurements && plotting.path_impairments
    %figure('Name', 'Eye Diagram: After Path Impairments');
    plotEyeDiagram(v_segments_uni(1, :), SpS, Tsym, 'Signal After Path Impairments (Victim Ch. 1)', 'Voltage (V)');
end

% =========================================================================
% 6. Simulating Multi-Drive Segmented MZM
% =========================================================================
fprintf('6. Simulating Multi-Drive Segmented MZM with Distributed E/O Response...\n');
optical_field_out_complex = apply_mzm_traveling_wave(v_segments_uni, Fs, mzm_params);
optical_power_mW = 1 * abs(optical_field_out_complex).^2;

if plotting.enable_all && plotting.eye_measurements && plotting.mzm_out
    %figure('Name', 'Eye Diagram: After MZM');
    plotEyeDiagram(optical_power_mW, SpS, Tsym, 'Optical Signal After MZM', 'Optical Power (mW)');
end
if plotting.enable_all && plotting.driver_mzm_interaction
    figure('Name', 'E/O Channel Frequency Responses');
    N_samples_plot = size(v_segments_uni, 2);
    if mod(N_samples_plot,2)==0, f_ax=[0:N_samples_plot/2, -(N_samples_plot/2-1):-1]*(Fs/N_samples_plot);
    else, f_ax=[0:(N_samples_plot-1)/2, -((N_samples_plot-1)/2):-1]*(Fs/N_samples_plot); end

    H_eo = calculate_mzm_eo_response(f_ax, mzm_params, Fs);
    w_ax = 2*pi*f_ax; Z_out=amp_params.Z_out_ohm; C_in=mzm_params.C_in_pF*1e-12;
    Z_C = 1./(1j*w_ax*C_in); Z_in_f=(mzm_params.Z_in_ohm*Z_C)./(mzm_params.Z_in_ohm+Z_C);
    Z_in_f(f_ax==0)=mzm_params.Z_in_ohm; H_int=Z_in_f./(Z_in_f+Z_out);

    f_plt_ghz = f_ax(f_ax>=0)/1e9;
    plot(f_plt_ghz, 20*log10(abs(H_int(f_ax>=0))),'r--','DisplayName','H_{interaction}(f)','LineWidth',1.5); hold on;
    plot(f_plt_ghz, 20*log10(abs(H_eo(f_ax>=0))),'b-.','DisplayName','H_{eo}(f)','LineWidth',1.5);
    plot(f_plt_ghz, 20*log10(abs(H_int(f_ax>=0).*H_eo(f_ax>=0))),'k-','DisplayName','H_{total}(f)','LineWidth',2);
    grid on; legend; title('Combined E/O Channel Linear Response'); xlabel('Frequency (GHz)');
    ylabel('Magnitude (dB)'); xlim([0, Fs/2e9]);
end

% =========================================================================
% 7. Simulating Optical Channel & 8. Photodetector
% =========================================================================
fprintf('7. Simulating Optical Channel...\n');
loss_lin = 10^(-(channel_params.fiber_length_km * channel_params.fiber_loss_db_per_km)/10);
[p_edfa, ~] = apply_edfa_stage(optical_power_mW * loss_lin, Fs, channel_params);
fprintf('8. Simulating Photodetector...\n');
pd_output_voltage = apply_photodetector_stage(p_edfa, Fs, pd_params);

if plotting.enable_all && plotting.eye_measurements && plotting.pd_out
    %figure('Name', 'Eye Diagram: After Photodetector (Before DSP)');
    plotEyeDiagram(pd_output_voltage, SpS, Tsym, 'Received Signal After PD (Before DSP)', 'Voltage (V)');
end




% =========================================================================
% 9. DSP Simulation (Resample, Equalize, Decide)
% =========================================================================
fprintf('9. Simulating Receiver DSP...\n');
rx_symbols_sampled = pd_output_voltage(round(SpS/2):SpS:end);
rx_ac = rx_symbols_sampled - mean(rx_symbols_sampled);
rms_power = sqrt(mean(rx_ac.^2));
rx_norm = rx_ac / rms_power;
ideal_train_unnorm = symbTx_mapped_norm(1:eq_params.training_symbols);
ideal_train_ac = ideal_train_unnorm - mean(pam_levels_norm);
ideal_rms = sqrt(mean(ideal_train_ac.^2));
ideal_train_norm = ideal_train_ac / ideal_rms;
pam_ac = pam_levels_norm - mean(pam_levels_norm);
pam_norm_eq = pam_ac / ideal_rms;

if eq_params.use_eq
    switch eq_params.type
        case 'LMS_DD'
            [rx_eq_norm, eq_taps] = apply_lms_dd_equalizer(rx_norm, eq_params, pam_norm_eq, ideal_train_norm);
        case 'Volterra'
            [rx_eq_norm, eq_taps_lin, ~] = apply_volterra_dd_equalizer(rx_norm, eq_params, pam_norm_eq, ideal_train_norm);
    end
    if plotting.enable_all && plotting.eq_out
        if strcmpi(eq_params.type,'Volterra'), taps_for_eye=eq_taps_lin; nTaps=eq_params.nTaps_linear; else, taps_for_eye=eq_taps; nTaps=eq_params.nTaps; end
        upsampled_taps=zeros(1,(nTaps-1)*SpS+1); upsampled_taps(1:SpS:end)=taps_for_eye;
        pd_volt_norm=(pd_output_voltage-mean(pd_output_voltage))/rms_power;
        oversampled_eq=conv(pd_volt_norm,upsampled_taps,'same');
        %figure('Name','Eye Diagram: After Equalization (Oversampled)');
        plotEyeDiagram(oversampled_eq,SpS,Tsym,['Signal After ' upper(eq_params.type) ' EQ (Reconstructed)'],'Normalized Amplitude');
    end
    signal_for_decision = rx_eq_norm; pam_for_decision = pam_norm_eq;
else
    signal_for_decision = rx_norm; pam_for_decision = pam_norm_eq;
end

thresholds = pam_for_decision(1:M-1)+(pam_for_decision(2)-pam_for_decision(1))/2;
symbRx_indices=zeros(size(signal_for_decision));
symbRx_indices(signal_for_decision>=thresholds(3))=3;
symbRx_indices(signal_for_decision>=thresholds(2) & signal_for_decision<thresholds(3))=2;
symbRx_indices(signal_for_decision>=thresholds(1) & signal_for_decision<thresholds(2))=1;

% =========================================================================
% 10. BER Calculation & Final Plots
% =========================================================================
fprintf('10. Calculating BER...\n');
if eq_params.use_eq, discard=eq_params.nTaps_linear+eq_params.training_symbols; else, discard=10; end
[min_ber, aligned_bitsRx, aligned_bitsTx, ~, ~] = syncAndCalcBer(symbRx_indices, symbol_indices, bitsTx, M, discard);
if isempty(aligned_bitsRx)
    warning('BER Synchronization failed. Results may be inaccurate.');
    BER = NaN; FinalNumErrors = NaN; FinalNumBits = 0;
else
    FinalNumErrors=sum(aligned_bitsRx~=aligned_bitsTx);
    FinalNumBits=length(aligned_bitsRx);
    if FinalNumBits > 0, BER = FinalNumErrors/FinalNumBits; else, BER = NaN; end
end
fprintf('\n   ==================================================\n');
fprintf('   EQUALIZER TYPE: %s\n', upper(eq_params.type));
fprintf('   Final BER: %.3e (%d errors / %d bits)\n', BER, FinalNumErrors, FinalNumBits);
fprintf('   ==================================================\n\n');
if plotting.enable_all && plotting.constellation
    figure('Name',['Received Constellation (' upper(eq_params.type) ')']);
    plot(signal_for_decision(discard+1:end),'.'); hold on;
    plot(pam_for_decision, zeros(size(pam_for_decision)),'ro','MarkerSize',8,'LineWidth',2);
    title(['Normalized Samples After ' upper(eq_params.type) ' EQ']); grid on;
end
toc; fprintf('\nSimulation finished.\n');



Zout = amp_params.Z_out_ohm;
Zin  = mzm_params.Z_in_ohm;
C    = mzm_params.C_in_pF*1e-12;

Hdc = Zin/(Zin+Zout);

f1 = 32e9;  % Nyquist for 64 GBd
Zc = 1/(1j*2*pi*f1*C);
Zin_f = (Zin*Zc)/(Zin+Zc);
Hf1 = abs(Zin_f/(Zin_f+Zout));

fprintf("H_int(DC)=%.3f, |H_int(32GHz)|=%.3f\n", Hdc, Hf1);
fprintf("Max Vpp at MZM in with vout_max=%.3f is ~%.3f Vppd (DC bound)\n", ...
        amp_params.vout_max, 2*amp_params.vout_max*Hdc);



% =========================================================================
% Helper Function for BER Calculation
% =========================================================================
function [min_ber, aligned_bitsRx, aligned_bitsTx, aligned_symbRx, aligned_symbTx] = syncAndCalcBer(symbRx, symbTx, bitsTx, M, discard)
max_d=200; min_ber=1; best_d=0;
aligned_bitsRx = []; aligned_bitsTx = [];
aligned_symbRx = []; aligned_symbTx = [];

for d = -max_d:max_d
    rx_s = discard+1; tx_s = discard+1;
    if d>=0, rx_i=(rx_s+d):length(symbRx); tx_i=tx_s:(length(symbTx)-d);
    else, rx_i=rx_s:(length(symbRx)+d); tx_i=(tx_s-d):length(symbTx); end

    len=min(length(rx_i),length(tx_i));
    if len<=0, continue; end

    rx_seg=symbRx(rx_i(1:len));
    tx_seg=symbTx(tx_i(1:len));

    [~,ber]=biterr(rx_seg(:), tx_seg(:));

    if ber<min_ber, min_ber=ber; best_d=d; end
    if min_ber==0, break; end
end

d=best_d; rx_s=discard+1; tx_s=discard+1;
if d>=0, rx_i=(rx_s+d):length(symbRx); tx_i=tx_s:(length(symbTx)-d);
else, rx_i=rx_s:(length(symbRx)+d); tx_i=(tx_s-d):length(symbTx); end

len=min(length(rx_i),length(tx_i));
if len > 0
    aligned_symbRx=symbRx(rx_i(1:len));
    aligned_symbTx=symbTx(tx_i(1:len));
    aligned_bitsRx=reshape(de2bi(aligned_symbRx(:),log2(M),'left-msb')',[],1);
    aligned_bitsTx=reshape(bitsTx(tx_i(1:len),:)',[],1);
end
end