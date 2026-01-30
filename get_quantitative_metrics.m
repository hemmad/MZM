function get_quantitative_metrics()
% GET_QUANTITATIVE_METRICS
% Calculates statistical error metrics for DAC and Amplifier validation
% to satisfy "Quantitative Comparison" requirements.

    clc; close all;
    fprintf('======================================================\n');
    fprintf('   QUANTITATIVE COMPARISON METRICS GENERATOR\n');
    fprintf('======================================================\n\n');

    %% PART 1: DAC QUANTITATIVE ANALYSIS (Fig 6a Validation)
    fprintf('--- 1. Calculating DAC Metrics (Theory vs Simulation) ---\n');
    
    % Parameters matching Slide 11 / Figure 6a
    Fs = 92e9; 
    p.enob_dc = 6.5; 
    p.bw = 22e9; 
    p.order = 5; % 10th order Gaussian (n=5)
    fB = Fs/2;
    
    % Frequencies to simulate (sparse points)
    f_sim = [1, 5, 10, 15, 18, 20, 22, 24] * 1e9;
    
    % Case A: High Jitter (800 fs)
    sigma_800 = 800e-15;
    y_theory_800 = calc_dac_theory(f_sim, p.enob_dc, sigma_800, p.bw, p.order, fB);
    y_sim_800    = run_dac_sim(f_sim, Fs, p, sigma_800);
    
    % Case B: Low Jitter (1 fs - Quantization Limited)
    sigma_1 = 1e-15;
    y_theory_1 = calc_dac_theory(f_sim, p.enob_dc, sigma_1, p.bw, p.order, fB);
    y_sim_1    = run_dac_sim(f_sim, Fs, p, sigma_1);
    
    % --- Calculate Errors ---
    % Error Vector
    err_800 = y_theory_800 - y_sim_800;
    err_1   = y_theory_1 - y_sim_1;
    
    % RMSE (Root Mean Square Error)
    rmse_800 = sqrt(mean(err_800.^2));
    rmse_1   = sqrt(mean(err_1.^2));
    
    % Max Absolute Error
    max_err_800 = max(abs(err_800));
    max_err_1   = max(abs(err_1));
    
    % Print DAC Table
    fprintf('\nDAC VALIDATION RESULTS (ENoB):\n');
    fprintf('| %-20s | %-12s | %-12s |\n', 'Metric', '800 fs Case', '1 fs Case');
    fprintf('|%s|\n', repmat('-',1,52));
    fprintf('| %-20s | %.4f bits   | %.4f bits   |\n', 'RMSE', rmse_800, rmse_1);
    fprintf('| %-20s | %.4f bits   | %.4f bits   |\n', 'Max Abs Error', max_err_800, max_err_1);
    fprintf('| %-20s | %.2f %%       | %.2f %%       |\n', 'Avg Accuracy', (1 - mean(abs(err_800)./y_theory_800))*100, (1 - mean(abs(err_1)./y_theory_1))*100);
    fprintf('======================================================\n\n');


    %% PART 2: AMPLIFIER QUANTITATIVE ANALYSIS (NMSE)
    fprintf('--- 2. Calculating Amplifier Metrics (NMSE) ---\n');
    fprintf('    (Simulating TPF Reference vs Extracted Memory Polynomial)\n');

    % 1. Generate Input Signal (Random Envelope)
    N = 5000;
    Fs_amp = 100e6; % 100 MHz sample rate
    input_sig = (randn(N,1) + 1j*randn(N,1));
    input_sig = input_sig / max(abs(input_sig)); % Normalize 0 to 1
    
    % 2. Generate "Measured" Data using TPF Model (The Reference)
    % Using parameters from your slides
    tpf_params.tau = 1e-6;   % 1 us
    tpf_params.k_th = 0.15;  % Strength
    output_measured = apply_tpf_model(input_sig, Fs_amp, tpf_params);
    
    % 3. Extract Memory Polynomial Coefficients (The Model)
    % Using sparse delays from your slides: [0, 1, 5, 10] samples (scaled for this Fs)
    delays = [0, 1, 3, 5]; 
    orders = [1, 3, 5];
    
    [y_modeled, ~] = train_and_predict_mp(input_sig, output_measured, delays, orders);
    
    % 4. Calculate NMSE
    % Error signal
    error_sig = output_measured - y_modeled;
    
    % Power calculations
    p_error = sum(abs(error_sig).^2);
    p_ref   = sum(abs(output_measured).^2);
    
    nmse_db = 10 * log10(p_error / p_ref);
    
    % Print Amp Table
    fprintf('\nAMPLIFIER MODELING ACCURACY:\n');
    fprintf('| %-25s | %-15s |\n', 'Metric', 'Value');
    fprintf('|%s|\n', repmat('-',1,45));
    fprintf('| %-25s | %.2f dB       |\n', 'NMSE', nmse_db);
    fprintf('| %-25s | %.2f %%        |\n', 'Fitting Accuracy', 100*(1 - (p_error/p_ref)));
    fprintf('======================================================\n');
    
    if nmse_db < -35
        fprintf('RESULT: Excellent Fit (NMSE < -35 dB)\n');
    elseif nmse_db < -30
        fprintf('RESULT: Good Fit (NMSE < -30 dB)\n');
    else
        fprintf('RESULT: Moderate Fit\n');
    end
end

%% ========================================================================
%  HELPER FUNCTIONS: DAC
% ========================================================================
function val = calc_dac_theory(f, enob_dc, sigma, bw, n, fB)
    term_jit = -0.5 * log2(1 + 6 * ((2.^enob_dc) .* pi .* f .* sigma).^2);
    H_sq = exp(-log(2) * (f./bw).^(2*n));
    term_filt = log2(sqrt(H_sq));
    v = linspace(0, fB, 1000);
    Hv_sq = exp(-log(2) * (v./bw).^(2*n));
    pg = trapz(v, Hv_sq) / fB;
    term_pg = -0.5 * log2(pg);
    val = enob_dc + term_jit + term_filt + term_pg;
    val(val<0) = 0;
end

function val = run_dac_sim(freqs, Fs, p, sigma)
    val = zeros(size(freqs));
    
    % Setup params
    dp.bits = p.enob_dc; 
    dp.bw = Fs/2; % Bypass internal filter (we filter externally)
    dp.jitter_rms = sigma; 
    dp.jitter_model = 'derivative';
    dp.v_min = -1; dp.v_max = 1;
    
    for k=1:length(freqs)
        f_target = freqs(k);
        N = 2^15; % 32768 samples
        
        % --- CRITICAL: ENFORCE COHERENT SAMPLING ---
        % This prevents spectral leakage which ruins SINAD calcs
        num_cycles = round(f_target * N / Fs);
        % Adjust input frequency to be perfectly on-bin
        f_coherent = num_cycles * Fs / N; 
        
        t = (0:N-1)/Fs; 
        sig = sin(2*pi*f_coherent*t);
        
        % Run DAC
        out_raw = simulate_dac_stage(sig, Fs, dp);
        
        % Apply External Super-Gaussian Filter (Matches Theory)
        f_ax = ((-N/2):(N/2-1))*(Fs/N);
        H = exp(-0.5*log(2)*(abs(f_ax)./p.bw).^(2*p.order));
        out = real(ifft(ifftshift(fftshift(fft(out_raw)).*H(:)')));
        
        % --- ROBUST SINAD CALCULATION ---
        % Use a window to be safe, though coherence helps
        win = hann(N);
        spec = abs(fft(out .* win(:)') / N).^2;
        
        % Find Signal Power (Peak)
        [Ps, idx] = max(spec(1:N/2));
        
        % Calculate Noise Power (Sum of non-signal bins)
        % We exclude the DC bin (1) and the Signal bin (idx) +/- 3 bins width
        mask = true(size(spec(1:N/2)));
        mask(1) = false; % DC
        mask(max(1, idx-5) : min(N/2, idx+5)) = false; % Signal peak width
        
        Pn = sum(spec(mask));
        
        % Scaling factor for Hann window power loss
        scale_factor = sum(win.^2) / N; 
        
        if Pn < 1e-25, Pn = 1e-25; end
        
        % Calculate SINAD
        sinad_db = 10*log10(Ps/Pn);
        
        % Convert to ENoB
        enob_calc = (sinad_db - 1.76) / 6.02;
        
        % Sanity clamp (Physical limit is enob_dc)
        if enob_calc > p.enob_dc, enob_calc = p.enob_dc; end
        if enob_calc < 0, enob_calc = 0; end
        
        val(k) = enob_calc;
    end
end

%% ========================================================================
%  HELPER FUNCTIONS: AMP (TPF & MP)
% ========================================================================
function y = apply_tpf_model(x, Fs, p)
    % Vuolevi Thermal Power Feedback (simplified for quantitative check)
    pdiss = abs(x).^2;
    dt = 1/Fs;
    alpha = exp(-dt/p.tau);
    % Filter P_diss to get Temp variation
    temp_var = filter([1-alpha], [1, -alpha], pdiss);
    % Gain modulation
    g_th = 1 ./ (1 + p.k_th * temp_var);
    y = x .* g_th;
end

function [y_pred, coeffs] = train_and_predict_mp(x, y_target, delays, orders)
    % Build Regression Matrix H
    N = length(x);
    H = [];
    
    for d = delays
        x_d = [zeros(d,1); x(1:end-d)]; % Apply delay
        for k = orders
            % Basis function: x(n-d) * |x(n-d)|^(k-1)
            basis = x_d .* (abs(x_d).^(k-1));
            H = [H, basis];
        end
    end
    
    % Valid samples only (remove startup transients from delay)
    max_d = max(delays);
    H_valid = H(max_d+1:end, :);
    y_valid = y_target(max_d+1:end);
    
    % Least Squares Extraction
    coeffs = pinv(H_valid) * y_valid;
    
    % Predict
    y_pred_valid = H_valid * coeffs;
    
    % Pad output to match input length
    y_pred = [zeros(max_d,1); y_pred_valid];
end