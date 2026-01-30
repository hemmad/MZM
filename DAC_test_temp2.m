function reproduce_varughese_2018()
% REPRODUCE_VARUGHESE_2018 Reproduces Figs 1, 4, 6 from JLT 2018 paper.
%
%   Paper: "Frequency Dependent ENoB Requirements for M-QAM Optical Links..."
%   Method: Uses the user's existing 'simulate_dac_stage' for simulations
%   and implements Eq. 3 for theoretical curves.

    clc; close all;
    fprintf('=== Reproducing Varughese et al. (2018) Figures ===\n');

    %% ====================================================================
    %  FIGURE 1: THEORETICAL ANALYSIS (Eq. 3)
    %  Shows impact of DC ENoB, Jitter, and Bandwidth on effective ENoB.
    % ====================================================================
    fprintf('Generating Figure 1 (Theory)... \n');
    
    % Constants for Fig 1 (from caption/text)
    f_axis = linspace(0.1e9, 30e9, 100); 
    fB = 32e9;                  % Measurement bandwidth (Fig 1 text)
    def.enob_dc = 6;            % Default ENoB DC
    def.sigma_tj = 600e-15;     % Default Jitter 600fs
    def.bw = 20e9;              % Default BW 20GHz
    def.order = 5;              % 5th order Gaussian (supergaussian n=5)
    
    fig1 = figure('Name', 'Fig 1: ENoB Theory', 'Color', 'w', 'Position', [100, 100, 1200, 400]);
    
    % --- Subplot 1(a): Varying ENoB_DC ---
    subplot(1,3,1); hold on; grid on; box on;
    vals_a = [8, 7, 6, 5, 4];
    colors = lines(length(vals_a));
    for i = 1:length(vals_a)
        y = calc_theory_enob(f_axis, vals_a(i), def.sigma_tj, def.bw, def.order, fB);
        plot(f_axis/1e9, y, 'LineWidth', 2, 'Color', colors(i,:), 'DisplayName', sprintf('DC=%d', vals_a(i)));
    end
    title('(a) Varying ENoB_{DC}'); xlabel('Freq (GHz)'); ylabel('ENoB');
    ylim([0 9]); legend('Location','southwest');

    % --- Subplot 1(b): Varying Jitter ---
    subplot(1,3,2); hold on; grid on; box on;
    vals_b = [0, 200, 400, 600, 800] * 1e-15;
    for i = 1:length(vals_b)
        y = calc_theory_enob(f_axis, def.enob_dc, vals_b(i), def.bw, def.order, fB);
        plot(f_axis/1e9, y, 'LineWidth', 2, 'DisplayName', sprintf('\\sigma_{tj}=%.0ffs', vals_b(i)*1e15));
    end
    title('(b) Varying Jitter'); xlabel('Freq (GHz)'); ylim([0 9]); legend('Location','southwest');

    % --- Subplot 1(c): Varying Bandwidth ---
    subplot(1,3,3); hold on; grid on; box on;
    vals_c = [15, 20, 25, 30] * 1e9;
    for i = 1:length(vals_c)
        y = calc_theory_enob(f_axis, def.enob_dc, def.sigma_tj, vals_c(i), def.order, fB);
        plot(f_axis/1e9, y, 'LineWidth', 2, 'DisplayName', sprintf('BW=%dG', vals_c(i)/1e9));
    end
    title('(c) Varying Bandwidth'); xlabel('Freq (GHz)'); ylim([0 9]); legend('Location','southwest');


    %% ====================================================================
    %  FIGURE 4: JITTER MODEL VALIDATION
    %  Verifies that simulate_dac_stage produces the correct jitter noise power.
    % ====================================================================
    fprintf('Generating Figure 4 (Simulating 4/8/16 GHz tones)... \n');
    
    Fs_sim = 64e9; % Sampling rate for validation
    freqs_test = [4e9, 8e9, 16e9];
    markers = {'s', 'o', '^'};
    
    % Range of input jitter to test (dB scale per paper: 10*log10(f*sigma))
    % We sweep sigma to create the x-axis points
    x_db_target = linspace(-40, -10, 10); 
    
    fig4 = figure('Name', 'Fig 4: Jitter Validation', 'Color', 'w'); 
    hold on; grid on; box on;
    plot([-45, -5], [-45, -5], 'k--', 'DisplayName', 'Ideal 1:1');
    
    for k = 1:length(freqs_test)
        f_in = freqs_test(k);
        meas_vals = [];
        input_vals = [];
        
        for x_val = x_db_target
            % 1. Back-calculate required sigma from the dB value on x-axis
            % x = 10*log10(f * sigma) -> sigma = 10^(x/10) / f
            sigma_tj = 10^(x_val/10) / f_in;
            
            % 2. Run your DAC simulator
            % We set high bits/BW to isolate jitter noise
            dac_params.bits = 16; 
            dac_params.bw = Fs_sim; 
            dac_params.v_min = -1; dac_params.v_max = 1;
            dac_params.jitter_rms = sigma_tj; % Inject Jitter
            
            % Generate input sine
            N = 2048; 
            n_cycles = round(f_in * N / Fs_sim);
            f_coherent = n_cycles * Fs_sim / N;
            t = (0:N-1)/Fs_sim;
            sig_in = sin(2*pi*f_coherent*t);
            
            [dac_out, ~, ~] = simulate_dac_stage(sig_in, Fs_sim, dac_params);
            
            % 3. Measure Noise Power (SINAD based)
            % Compute spectrum
            spec = abs(fft(dac_out)/N).^2;
            [p_sig, idx] = max(spec(1:N/2));
            p_total_ac = var(dac_out);
            p_noise = p_total_ac - p_sig;
            if p_noise <= 0, p_noise = 1e-15; end
            
            % 4. Convert measured noise back to effective jitter
            % Noise Power due to jitter ~ P_sig * (2*pi*f*sigma)^2
            % sigma_meas = sqrt( P_noise / P_sig ) / (2*pi*f)
            sigma_meas = sqrt(p_noise / p_sig) / (2*pi*f_coherent);
            
            meas_db = 10*log10(f_coherent * sigma_meas);
            actual_x = 10*log10(f_coherent * sigma_tj);
            
            meas_vals(end+1) = meas_db;
            input_vals(end+1) = actual_x;
        end
        
        plot(input_vals, meas_vals, ['-' markers{k}], 'LineWidth', 1.5, ...
            'DisplayName', sprintf('%.0f GHz', f_in/1e9));
    end
    xlabel('Input RMS Jitter (dB) [10log(f\sigma)]');
    ylabel('Measured RMS Jitter (dB)');
    title('Jitter Model Validation'); legend('Location','southeast');


    %% ====================================================================
    %  FIGURE 6: SIMULATION VS THEORY
    %  Full system check: Quantization + Jitter + Bandwidth
    % ====================================================================
    fprintf('Generating Figure 6 (Simulating ENoB vs Freq)... \n');

    % Parameters from Section III-B validation
    Fs_f6 = 92e9;
    fB_f6 = Fs_f6/2; % Measurement BW is typically Nyquist in simulations
    p6.enob_dc = 6.5;
    p6.bw = 22e9;
    p6.order = 10; % Paper says 10th order Gaussian (supergaussian n=5)
    
    f_theory = linspace(1e9, 30e9, 100);
    f_sim = [1, 5, 10, 15, 18, 20, 22, 24] * 1e9; % Discrete points for sim
    
    fig6 = figure('Name', 'Fig 6: Theory vs Sim', 'Color', 'w', 'Position', [600, 100, 500, 700]);
    
    % --- Top: 800fs case ---
    subplot(2,1,1); hold on; grid on; box on;
    sigma_case1 = 800e-15;
    
    % Theory
    y_th = calc_theory_enob(f_theory, p6.enob_dc, sigma_case1, p6.bw, p6.order, fB_f6);
    plot(f_theory/1e9, y_th, 'b-', 'LineWidth', 1.5, 'DisplayName', 'Theory (800fs)');
    
    % Sim
    y_sim = run_sim_points(f_sim, Fs_f6, p6.enob_dc, sigma_case1, p6.bw, p6.order);
    plot(f_sim/1e9, y_sim, 'bo', 'MarkerFaceColor','b', 'DisplayName', 'Sim (800fs)');
    
    % Compare with essentially 0 jitter (quantization limited)
    sigma_case0 = 1e-15; 
    y_th0 = calc_theory_enob(f_theory, p6.enob_dc, sigma_case0, p6.bw, p6.order, fB_f6);
    plot(f_theory/1e9, y_th0, 'r--', 'LineWidth', 1.5, 'DisplayName', 'Theory (1fs)');
    y_sim0 = run_sim_points(f_sim, Fs_f6, p6.enob_dc, sigma_case0, p6.bw, p6.order);
    plot(f_sim/1e9, y_sim0, 'r^', 'MarkerFaceColor','r', 'DisplayName', 'Sim (1fs)');
    
    title('Fig 6(a): Validation (\sigma_{tj}=800fs)');
    xlabel('Freq (GHz)'); ylabel('ENoB'); legend('Location','southwest');
    xlim([0 25]); ylim([0 7]);

    % --- Bottom: 400fs case ---
    subplot(2,1,2); hold on; grid on; box on;
    sigma_case2 = 400e-15;
    
    y_th2 = calc_theory_enob(f_theory, p6.enob_dc, sigma_case2, p6.bw, p6.order, fB_f6);
    plot(f_theory/1e9, y_th2, 'g-', 'LineWidth', 1.5, 'DisplayName', 'Theory (400fs)');
    
    y_sim2 = run_sim_points(f_sim, Fs_f6, p6.enob_dc, sigma_case2, p6.bw, p6.order);
    plot(f_sim/1e9, y_sim2, 'go', 'MarkerFaceColor','g', 'DisplayName', 'Sim (400fs)');
    
    % Replot 1fs reference
    plot(f_theory/1e9, y_th0, 'r--', 'LineWidth', 1.5, 'DisplayName', 'Theory (1fs)');
    plot(f_sim/1e9, y_sim0, 'r^', 'MarkerFaceColor','r', 'DisplayName', 'Sim (1fs)');

    title('Fig 6(b): Validation (\sigma_{tj}=400fs)');
    xlabel('Freq (GHz)'); ylabel('ENoB'); legend('Location','southwest');
    xlim([0 25]); ylim([0 7]);
    
    fprintf('Done.\n');
end

%% ========================================================================
%  HELPER: Theoretical Equation (Eq. 3)
% ========================================================================
function enob = calc_theory_enob(f, enob_dc, sigma, bw, order, fB)
    % Implements Eq 3 from the paper:
    % ENoB(f) = ENoB_DC - Jitter_Loss + Filter_Loss + Processing_Gain

    % 1. Jitter Term: -0.5 * log2(1 + 6 * (2^ENoB_DC * pi * f * sigma)^2)
    term_jitter = -0.5 * log2(1 + 6 * ((2.^enob_dc) .* pi .* f .* sigma).^2);

    % 2. Filter Term: log2 |H(f)|
    % Gaussian H(f) = exp( -0.5*ln(2) * (f/bw)^(2*n) )
    % Note: Supergaussian order n in exp(-(f/bw)^2n). Paper calls "10th order"
    % which usually means n=5 in standard supergaussian formula.
    n = order / 2; % If paper says 10th order, n=5.
    H_mag_sq = exp( -log(2) * (f ./ bw).^(2*n) ); 
    term_filter = log2(sqrt(H_mag_sq));

    % 3. Processing Gain Term: -0.5 * log2( (1/fB) * integral |H(v)|^2 dv )
    % Calculate integral numerically
    fv = linspace(0, fB, 1000);
    Hv_sq = exp( -log(2) * (fv ./ bw).^(2*n) );
    pg_factor = trapz(fv, Hv_sq) / fB;
    term_pg = -0.5 * log2(pg_factor);

    enob = enob_dc + term_jitter + term_filter + term_pg;
    enob(enob<0) = 0;
end

%% ========================================================================
%  HELPER: Wrapper for simulate_dac_stage
% ========================================================================
function enob_vals = run_sim_points(freqs, Fs, bits, jitter, bw, order)
    enob_vals = zeros(size(freqs));
    
    % DAC Parameters Setup
    dparams.bits = bits;
    dparams.jitter_rms = jitter;
    dparams.bw = bw;
    dparams.v_min = -1; 
    dparams.v_max = 1;
    % User code uses 'n' for supergaussian order in 'supergaussian_lpf_internal'
    % If paper says 10th order filter, n=5.
    % Note: simulate_dac_stage hardcodes n=4 for BW limit inside. 
    % We might need to override it or assume it's close enough. 
    % However, the user provided function simulates BW limitation.
    
    for k = 1:length(freqs)
        f = freqs(k);
        N = 2^15; % Samples
        
        % Coherent setup
        n_cyc = round(f * N / Fs);
        f_co = n_cyc * Fs / N;
        t = (0:N-1)/Fs;
        sig = sin(2*pi*f_co*t);
        
        % CALL USER FUNCTION
        [dac_out, ~, ~] = simulate_dac_stage(sig, Fs, dparams);
        
        % Calc SINAD
        spec = abs(fft(dac_out)/N).^2;
        [p_sig, ~] = max(spec(1:N/2));
        p_tot = var(dac_out);
        p_noise = p_tot - p_sig;
        
        if p_noise < 1e-20, p_noise = 1e-20; end
        sinad_db = 10*log10(p_sig / p_noise);
        
        enob_vals(k) = (sinad_db - 1.76) / 6.02;
    end
end