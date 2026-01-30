function reproduce_fig13_amp_memory()
% REPRODUCE_FIG13_AMP_MEMORY
% Reproduces Figure 13 from Ku and Kenney (2003) "Behavioral Modeling of 
% Nonlinear RF Power Amplifiers Considering Memory Effects".
%
% This script tests 'apply_amplifier_stage_advanced.m' to visualize 
% dynamic AM/AM and AM/PM dispersion caused by memory effects.

    clc; close all;
    fprintf('Generating Figure 13 (Amplifier Memory Effects)...\n');

    % =====================================================================
    % 1. Signal Generation (Digitally Modulated Signal)
    % =====================================================================
    % The paper uses IS-95B (CDMA). We will use a filtered QAM signal 
    % to approximate the high-PAPR and random envelope statistics of CDMA.
    
    Fs = 100e9;              % High sampling rate for resolution
    Rs = 10e9;               % Symbol rate (10 GBaud)
    Sps = Fs/Rs;             % Samples per symbol
    N_sym = 4096;            % Number of symbols
    
    % Generate QAM symbols
    M = 16; % 16-QAM
    data = randi([0 M-1], N_sym, 1);
    mod_sig = qammod(data, M, 'UnitAveragePower', true);
    
    % Pulse Shaping (Root Raised Cosine) to create realistic envelope trajectories
    h_shape = rcosdesign(0.35, 6, Sps);
    signal_in_complex = upfirdn(mod_sig, h_shape, Sps);
    
    % Normalize Input Power so peak hits compression
    % We want the signal to sweep from linear to saturation to see the effect.
    max_val = max(abs(signal_in_complex));
    signal_in = (signal_in_complex / max_val); % Peak is 1.0 V
    
    % =====================================================================
    % 2. Amplifier Setup (Inducing Memory Effects)
    % =====================================================================
    amp_params = struct();
    amp_params.gain = 1.0;          % Unity gain for easier comparison
    amp_params.p1db_in = 0.5;       % Compression happens at 0.5 (mid-range of signal)
    amp_params.saturation_model = 'soft'; 
    amp_params.nf_db = 0;           % No noise for cleaner plot
    
    % --- CRITICAL: Memory Effect Settings ---
    % To match the wide dispersion in Fig 13, we need strong thermal memory.
    amp_params.enable_memory_effect = true;
    amp_params.memory_strength = 0.8;       % High strength for visibility
    amp_params.memory_tau_sec = 20e-9;      % 20ns thermal time constant
    
    % Filter settings (Linear memory)
    amp_params.bandwidth_3db = 30e9;
    amp_params.filter_order = 3;
    
    % =====================================================================
    % 3. Apply Amplifier Model
    % =====================================================================
    signal_out = apply_amplifier_stage_advanced(signal_in, Fs, amp_params);
    
    % =====================================================================
    % 4. Time Alignment & Data Extraction
    % =====================================================================
    % The amplifier filter introduces group delay. We must align input and 
    % output to plot meaningful AM/AM and AM/PM curves.
    
    [acor, lag] = xcorr(abs(signal_out), abs(signal_in));
    [~, I] = max(acor);
    delay_samp = lag(I);
    
    % Align signals
    if delay_samp >= 0
        in_aligned = signal_in(1:end-delay_samp);
        out_aligned = signal_out(delay_samp+1:end);
    else
        in_aligned = signal_in(-delay_samp+1:end);
        out_aligned = signal_out(1:end+delay_samp);
    end
    
    % Ensure equal lengths
    L = min(length(in_aligned), length(out_aligned));
    in_aligned = in_aligned(1:L);
    out_aligned = out_aligned(1:L);
    
    % --- Calculate Metrics ---
    % 1. Instantaneous Power (Scaled)
    P_in = abs(in_aligned).^2;
    P_out = abs(out_aligned).^2;
    
    % 2. Phase Difference (AM/PM)
    % Calculate phase of output relative to input
    % We remove the linear phase ramp (average delay) remaining
    raw_phase_diff = angle(out_aligned) - angle(in_aligned);
    
    % Unwrap and center
    phase_diff_deg = rad2deg(angle(exp(1j * raw_phase_diff))); 
    
    % Remove mean phase offset
    phase_diff_deg = phase_diff_deg - mean(phase_diff_deg);
    
    % =====================================================================
    % 5. Plotting (Recreating Fig 13)
    % =====================================================================
    figure('Name', 'Figure 13: PA Memory Effects', 'Color', 'w', 'Position', [100, 100, 1000, 500]);
    
    % --- Subplot (a): Input Power vs Output Power (AM/AM) ---
    subplot(1, 2, 1);
    % Downsample for plotting speed if too many points
    step = 5; 
    scatter(P_in(1:step:end), P_out(1:step:end), 5, 'k', 'filled', 'MarkerFaceAlpha', 0.2);
    
    grid on; box on;
    xlabel('Input Power [Scaled]');
    ylabel('Output Power [Scaled]');
    title('(a) AM/AM Response');
    % Mimic the dispersion look
    xlim([0 1.1]); 
    ylim([0 max(P_out)*1.1]);
    
    % --- Subplot (b): Input Power vs Phase Difference (AM/PM) ---
    subplot(1, 2, 2);
    
    % Add some artificial static AM/PM slope if the model is purely resistive 
    % (Standard 'soft' model often lacks static AM/PM, but memory adds spread).
    % If the plot is flat, it means the model lacks static phase distortion.
    % We plot the raw model output to show the memory spread.
    scatter(P_in(1:step:end), phase_diff_deg(1:step:end), 5, 'k', 'filled', 'MarkerFaceAlpha', 0.2);
    
    grid on; box on;
    xlabel('Input Power [Scaled]');
    ylabel('Output Phase [degree]'); % Deviation from linear
    title('(b) AM/PM Response');
    xlim([0 1.1]);
    
    % Adjust Y-limits to center the cloud
    y_center = mean(phase_diff_deg);
    ylim([y_center - 10, y_center + 10]);
    
    % Add Annotation
    sgtitle('Figure 13 Reproduction: Behavioral Modeling of PA Memory Effects', 'FontSize', 12, 'FontWeight', 'bold');
    
    fprintf('Figure generated.\nNote: Dispersion (thickness of the curve) indicates memory effects.\n');
end