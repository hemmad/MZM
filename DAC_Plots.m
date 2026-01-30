%% DAC Model Validation Plots

clear; close all; clc;



%% ========================================================================
%  FIGURE : Eye Diagrams with Different Jitter Levels
% =========================================================================


figure('Name', 'Eye Diagrams', 'Position', [100 100 1200 400]);

% Generate PAM-4 signal
Rs = 32e9;  % 32 GBaud
Fs = 128e9; % 128 GS/s
SpS = round(Fs/Rs);
Nsym = 2000;

rng(123);
symbols = randi([0 3], Nsym, 1);
pam4_levels = [0, 1/3, 2/3, 1];
baseband = pam4_levels(symbols + 1)';
signal_in = repelem(baseband, SpS);
signal_in = signal_in(:);

jitter_test = [0, 200e-15, 600e-15];  % 0, 200fs, 600fs
titles_eye = {'No Jitter', '\sigma_{tj} = 200 fs', '\sigma_{tj} = 600 fs'};

for i = 1:3
    subplot(1,3,i);
    
    % Clear dac_params for each iteration to avoid field conflicts
    clear dac_params_eye;
    dac_params_eye.bits = 8;
    dac_params_eye.bw = 40e9;
    dac_params_eye.v_min = 0;
    dac_params_eye.v_max = 1;
    
    if jitter_test(i) > 0
        % Use jitter-based noise model
        dac_params_eye.jitter_rms = jitter_test(i);
    else
        % Use SNR-based noise model (very high SNR = minimal noise)
        dac_params_eye.snr_db = 60;
    end
    
    [dac_out, ~, ~] = simulate_dac_stage(signal_in, Fs, dac_params_eye);
    
    % Plot eye diagram
    plot_eye(dac_out, SpS, 2);
    title(titles_eye{i}, 'FontSize', 12);
    xlabel('Time (UI)');
    ylabel('Amplitude');
end

sgtitle('PAM-4 Eye Diagrams: Effect of Timing Jitter (32 GBaud)', ...
        'FontSize', 14, 'FontWeight', 'bold');



%% ========================================================================


%% ========================================================================
%  HELPER FUNCTION: Eye Diagram Plotting
% =========================================================================
function plot_eye(signal, SpS, num_UI)
    signal = signal(:);
    samples_per_trace = num_UI * SpS;
    num_traces = floor(length(signal) / SpS) - num_UI;
    num_traces = min(num_traces, 300);  % Limit traces
    
    t_eye = linspace(0, num_UI, samples_per_trace);
    
    hold on;
    for k = 1:num_traces
        start_idx = (k-1) * SpS + 1;
        end_idx = start_idx + samples_per_trace - 1;
        if end_idx <= length(signal)
            plot(t_eye, signal(start_idx:end_idx), 'b-', 'LineWidth', 0.3, ...
                 'Color', [0 0 0.8 0.15]);
        end
    end
    hold off;
    xlim([0 num_UI]);
    grid on;
end

