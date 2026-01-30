% function signal_out = apply_amplifier_stage_advanced(signal_in, Fs, amp_params, save_params)
% % Safe, physically consistent driver model:
% % - Linear-by-default unless you explicitly enable compression/clipping
% % - NF noise injected in time-domain (robust)
% % - Optional bandwidth filter
% % - Optional thermal memory (off unless explicitly enabled)
% 
%     % ===========================
%     % Defaults
%     % ===========================
%     if ~isfield(amp_params,'gain'),          amp_params.gain = 10; end
%     if ~isfield(amp_params,'bandwidth_3db'), amp_params.bandwidth_3db = Fs/2; end
%     if ~isfield(amp_params,'filter_order'),  amp_params.filter_order = 3; end
% 
%     if ~isfield(amp_params,'nf_db'),         amp_params.nf_db = 0; end
% 
%     % Nonlinearity OFF by default unless user sets them
%     if ~isfield(amp_params,'enable_nonlinearity'), amp_params.enable_nonlinearity = false; end
%     if ~isfield(amp_params,'saturation_model'),    amp_params.saturation_model = 'soft'; end
%     if ~isfield(amp_params,'p1db_in'),             amp_params.p1db_in = inf; end  % Vpeak
%     if ~isfield(amp_params,'ip3_in'),              amp_params.ip3_in  = inf; end  % Vpeak
% 
%     % Rail clamp OFF by default unless specified
%     if ~isfield(amp_params,'vout_max'),            amp_params.vout_max = []; end  % Vpeak of Vdiff(t)
% 
%     % Thermal memory OFF by default unless explicitly enabled
%     enable_memory = isfield(amp_params,'enable_memory_effect') && amp_params.enable_memory_effect;
%     if enable_memory
%         if ~isfield(amp_params,'memory_tau_sec'),   amp_params.memory_tau_sec = 10e-6; end
%         if ~isfield(amp_params,'memory_strength'),  amp_params.memory_strength = 0.05; end
%     end
% 
%     kB = 1.38064852e-23; T0 = 290;
%     N  = length(signal_in);
%     Ts = 1/Fs;
% 
%     % ===========================
%     % Bandwidth filter
%     % ===========================
%     b = 1; a = 1;
%     if amp_params.bandwidth_3db < Fs/2
%         Wn = amp_params.bandwidth_3db/(Fs/2);
%         [b,a] = butter(amp_params.filter_order, Wn);
%     end
% 
%     % ===========================
%     % Thermal memory: modulate p1db threshold slowly (optional)
%     % ===========================
%     p1db_dynamic_v = amp_params.p1db_in;
%     if enable_memory && isfinite(amp_params.p1db_in)
%         fprintf('     Applying amplifier memory effects (TPF thermal model)...\n');
%         env = abs(hilbert(signal_in));
%         p_diss = env.^2;
% 
%         tau_th = amp_params.memory_tau_sec;
%         if tau_th < 2*Ts
%             tau_th = 2*Ts;
%         end
% 
%         alpha = exp(-Ts/tau_th);
%         thermal_response = filter(1-alpha, [1 -alpha], p_diss);
% 
%         mth = mean(thermal_response);
%         if mth > 1e-12
%             tnorm = thermal_response/mth;
%             p1db_dynamic_v = amp_params.p1db_in .* (1 - amp_params.memory_strength.*(tnorm-1));
%             p1db_dynamic_v = max(p1db_dynamic_v, amp_params.p1db_in*0.2);
%         end
%     end
% 
%     % ===========================
%     % Linear amplification
%     % ===========================
%     signal_linear = amp_params.gain * signal_in;
% 
%     % ===========================
%     % Optional nonlinearity
%     % ===========================
%     signal_component = signal_linear;
% 
%     if amp_params.enable_nonlinearity && isfinite(amp_params.p1db_in)
%         switch lower(amp_params.saturation_model)
%             case 'soft'
%                 compression_factor = 1 - 10^(-1/10);
%                 denom = 1 + (abs(signal_in)./p1db_dynamic_v).^2 .* compression_factor/(1-compression_factor);
%                 signal_component = signal_linear ./ denom;
%             case 'hard'
%                 p1db_out_v = p1db_dynamic_v * amp_params.gain * 10^(-1/10);
%                 sat_v = 1.1 * p1db_out_v;
%                 signal_component = max(min(signal_linear, sat_v), -sat_v);
%             otherwise
%                 signal_component = signal_linear;
%         end
%     end
% 
%     % Optional IMD3 (off unless finite ip3_in)
%     imd3_component = zeros(size(signal_in));
%     if amp_params.enable_nonlinearity && isfinite(amp_params.ip3_in) && amp_params.ip3_in > 0
%         ip3_scale = amp_params.gain/(amp_params.ip3_in^2);
%         imd3_component = -ip3_scale * signal_in.^3;
%     end
% 
%     % Optional rail clamp (independent of p1dB model)
%     if ~isempty(amp_params.vout_max)
%         signal_component = max(min(signal_component, amp_params.vout_max), -amp_params.vout_max);
%     end
% 
%     % ===========================
%     % Filtering
%     % ===========================
%     if amp_params.bandwidth_3db < Fs/2
%         signal_filtered = filter(b,a,signal_component);
%         imd3_filtered   = filter(b,a,imd3_component);
%     else
%         signal_filtered = signal_component;
%         imd3_filtered   = imd3_component;
%     end
% 
%     % ===========================
%     % Noise (robust time-domain)
%     % ===========================
%     NF_linear = 10^(amp_params.nf_db/10);
% 
%     % Use amplifier noise bandwidth (approx): min(BW_3dB, Fs/2)
%     B = min(amp_params.bandwidth_3db, Fs/2);
% 
%     % Equivalent output-referred thermal noise PSD scaled by gain^2
%     noise_density = (kB*T0 + kB*T0*(NF_linear-1)) * amp_params.gain^2;  % V^2/Hz (model)
%     noise_power   = noise_density * B;                                  % V^2
%     noise_std     = sqrt(max(noise_power, 0));
% 
%     white = noise_std * randn(size(signal_filtered));
%     if amp_params.bandwidth_3db < Fs/2
%         noise_td = filter(b,a,white);
%     else
%         noise_td = white;
%     end
% 
%     % ===========================
%     % Output (force real)
%     % ===========================
%     signal_out = real(signal_filtered + imd3_filtered + noise_td);
% 
%     % Save optional
%     if nargin > 3 && ~isempty(save_params) && isstruct(save_params) && isfield(save_params,'filename')
%         fprintf('     >> Saving amplifier I/O data to: %s\n', save_params.filename);
%         input_data = signal_in; output_data = signal_out;
%         save(save_params.filename,'input_data','output_data','Fs','amp_params');
%     end
% end








function signal_out = apply_amplifier_stage_advanced(signal_in, Fs, amp_params, save_params)

    persistent warned_model_source

    if isempty(warned_model_source)
        warned_model_source = false;
    end

    if isfield(amp_params, 'model_source') && ~warned_model_source
        if ~strcmpi(amp_params.model_source, 'measured')
            fprintf(['     [Notice] Amplifier model is behavioral (model_source="%s"). ', ...
                     'No measured AM/AM or AM/PM data is applied.\n'], amp_params.model_source);
            warned_model_source = true;
        end
    end


    % === Parameter Defaults ===
    if ~isfield(amp_params, 'gain'), amp_params.gain = 10; end
    if ~isfield(amp_params, 'bandwidth_3db'), amp_params.bandwidth_3db = Fs/2; end
    if ~isfield(amp_params, 'bandwidth_shape'), amp_params.bandwidth_shape = 'butterworth'; end
    if ~isfield(amp_params, 'filter_order'), amp_params.filter_order = 3; end
    if ~isfield(amp_params, 'nf_db'), amp_params.nf_db = 0; end
    max_input = max(abs(signal_in));
    if ~isfield(amp_params, 'p1db_in'), amp_params.p1db_in = max_input * 2; end
    if ~isfield(amp_params, 'ip3_in'), amp_params.ip3_in = amp_params.p1db_in * 3; end
    if ~isfield(amp_params, 'saturation_model'), amp_params.saturation_model = 'soft'; end

    kB = 1.38064852e-23; T0 = 290;
    N = length(signal_in);
    Ts = 1 / Fs;

    % =====================================================================
    % THERMAL MEMORY EFFECT
    % =====================================================================
    enable_memory = isfield(amp_params, 'enable_memory_effect') && amp_params.enable_memory_effect;

    if enable_memory
        fprintf('     Applying amplifier memory effects (Vuolevi TPF model)...\n');


        if ~isfield(amp_params, 'memory_tau_sec')
            amp_params.memory_tau_sec = 10e-6;  % 10 µs [CORRECTED from 50 ps]
        end

        if ~isfield(amp_params, 'memory_strength')
            amp_params.memory_strength = 0.15;
        end

        % =================================================================
        % STEP 1: Dissipated Power
        % =================================================================

        signal_envelope = abs(hilbert(signal_in));  % |x(t)| via Hilbert
        power_envelope = signal_envelope.^2;         % |x(t)|² ∝ p_DISS

        % =================================================================
        % STEP 2: Thermal Impedance Filter
        % =================================================================

        tau_th = amp_params.memory_tau_sec;

        % Validate against Nyquist
        if tau_th < 2 * Ts
            warning('τ_TH=%.2e s < 2·Ts. Clamping to minimum.', tau_th);
            tau_th = 2 * Ts;
        end

        alpha_th = exp(-Ts / tau_th);    % α = e^(-Ts/τ)
        b_th = 1 - alpha_th;              % Numerator coefficient
        a_th = [1, -alpha_th];            % Denominator coefficients

        % Convolution: ΔT(t) = Z_TH * p_DISS
        thermal_response = filter(b_th, a_th, power_envelope);

        % =================================================================
        % STEP 3: Gain Modulation (TPF)
        % =================================================================


        mean_thermal = mean(thermal_response);
        if mean_thermal > 1e-12
            thermal_normalized = thermal_response / mean_thermal;
            p1db_dynamic_v = amp_params.p1db_in * ...
                (1 - amp_params.memory_strength * (thermal_normalized - 1));
        else
            p1db_dynamic_v = amp_params.p1db_in * ones(size(signal_in));
        end

        % Physical limits
        p1db_dynamic_v = max(p1db_dynamic_v, amp_params.p1db_in * 0.1);
        p1db_dynamic_v = min(p1db_dynamic_v, amp_params.p1db_in * 2.0);
    else
        p1db_dynamic_v = amp_params.p1db_in;
    end

    % =====================================================================
    % AMPLIFIER BANDWIDTH FILTER
    % =====================================================================
    b = 1; a = 1;
    if amp_params.bandwidth_3db < Fs/2
        Wn = amp_params.bandwidth_3db / (Fs/2);
        [b, a] = butter(amp_params.filter_order, Wn);
    end

    % =====================================================================
    % NONLINEAR AMPLIFICATION
    % =====================================================================
    switch lower(amp_params.saturation_model)
        case 'soft'
            compression_factor = 1 - 10^(-1/10);
            signal_linear = signal_in * amp_params.gain;
            compression_scale = 1 ./ (1 + (abs(signal_in) ./ p1db_dynamic_v).^2 ...
                * compression_factor / (1 - compression_factor));
            signal_component = signal_linear .* compression_scale;
        case 'hard'
            p1db_out_v = p1db_dynamic_v * amp_params.gain * 10^(-1/10);
            saturation_v = p1db_out_v * 1.1;
            signal_linear = signal_in * amp_params.gain;
            signal_component = sign(signal_linear) .* min(abs(signal_linear), saturation_v);
        case 'tanh'
            scale_factor = 1.5;
            signal_norm = signal_in ./ p1db_dynamic_v * scale_factor;
            signal_component = amp_params.gain * p1db_dynamic_v .* tanh(abs(signal_norm)) ...
                .* exp(1j * angle(signal_in));
        otherwise
            compression_factor = 1 - 10^(-1/10);
            signal_linear = signal_in * amp_params.gain;
            compression_scale = 1 ./ (1 + (abs(signal_in) ./ p1db_dynamic_v).^2 ...
                * compression_factor / (1 - compression_factor));
            signal_component = signal_linear .* compression_scale;
    end

    % IMD3
    if isfield(amp_params, 'ip3_in') && amp_params.ip3_in > 0
        ip3_scale = amp_params.gain / (amp_params.ip3_in^2);
        imd3_component = -ip3_scale * signal_in.^3;
    else
        imd3_component = zeros(size(signal_in));
    end

    % =====================================================================
    % FILTERING
    % =====================================================================
    if amp_params.bandwidth_3db < Fs/2
        signal_filtered = filter(b, a, signal_component);
        imd3_filtered = filter(b, a, imd3_component);
    else
        signal_filtered = signal_component;
        imd3_filtered = imd3_component;
    end

    % =====================================================================
    % NOISE
    % =====================================================================
    use_freq_dependent_nf = isfield(amp_params, 'nf_freq_vector') && ...
                            isfield(amp_params, 'nf_db_vector') && ...
                            ~isempty(amp_params.nf_freq_vector);
    if use_freq_dependent_nf
        if mod(N, 2) == 0, f_axis = [0:N/2, -(N/2-1):-1] * (Fs/N);
        else, f_axis = [0:(N-1)/2, -((N-1)/2):-1] * (Fs/N); end
        nf_db_interp = interp1(amp_params.nf_freq_vector, amp_params.nf_db_vector, abs(f_axis), 'linear', 'extrap');
        NF_linear = 10.^(nf_db_interp / 10);
        noise_density = (kB * T0 + kB * T0 * (NF_linear - 1)) * amp_params.gain^2;
        [H_vec, ~] = freqz(b, a, f_axis, Fs);
        H_sq = abs(H_vec(:).').^2;
        final_density = noise_density(:).' .* H_sq;
        shaping = sqrt(final_density * Fs);
        white = (randn(1, N) + 1j * randn(1, N)) / sqrt(2);
        noise_td = real(ifft(white .* shaping));
    else
        NF_linear = 10^(amp_params.nf_db / 10);
        noise_density = (kB * T0 + kB * T0 * (NF_linear - 1)) * amp_params.gain^2;
        noise_power = noise_density * (Fs/2);
        noise_std = sqrt(noise_power);
        white = noise_std * randn(size(signal_filtered));
        if amp_params.bandwidth_3db < Fs/2, noise_td = filter(b, a, white);
        else, noise_td = white; end
    end

    % =====================================================================
    % OUTPUT
    % =====================================================================
    signal_out = signal_filtered + imd3_filtered + noise_td;

    % Save data if requested
    if nargin > 3 && ~isempty(save_params) && isstruct(save_params) && isfield(save_params, 'filename')
        fprintf('     >> Saving amplifier I/O data to: %s\n', save_params.filename);
        input_data = signal_in; output_data = signal_out;
        save(save_params.filename, 'input_data', 'output_data', 'Fs', 'amp_params');
    end
end  
