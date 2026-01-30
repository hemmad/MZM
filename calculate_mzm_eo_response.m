function H_eo = calculate_mzm_eo_response(f_axis, mzm_params, Fs)
    % Calculates the MZM Electro-Optic (E/O) frequency response.
    % This models the effects of a traveling-wave electrode structure, including:
    %   1. Velocity Mismatch: Between the optical wave and the RF drive signal.
    %   2. RF Attenuation: Frequency-dependent loss of the RF signal along the electrode.
    %
    % f_axis:       Vector of frequencies for the simulation (Hz), FFT-ordered.
    % mzm_params:   Structure with MZM and TW-electrode parameters.
    % Fs:           Sampling frequency (Hz).
    %
    % Returns the complex transfer function H_eo(f).

    % --- Parameter Setup & Defaults ---
    % These new parameters should be added to define_mzm_params.m or the main script.
    if ~isfield(mzm_params, 'n_opt'), mzm_params.n_opt = 2.2; end % Optical group index
    if ~isfield(mzm_params, 'n_rf'), mzm_params.n_rf = 2.4; end   % RF effective index
    if ~isfield(mzm_params, 'rf_loss_db_per_cm_at_ghz'), mzm_params.rf_loss_db_per_cm_at_ghz = 0.5; end
    if ~isfield(mzm_params, 'rf_loss_ref_freq'), mzm_params.rf_loss_ref_freq = 50e9; end
    if ~isfield(mzm_params, 'L_active'), error('mzm_params.L_active (total electrode length) is required.'); end

    L = mzm_params.L_active; % Total active length in meters
    c = mzm_params.c;        % Speed of light from mzm_params

    % --- 1. Calculate RF Attenuation Constant (alpha_rf) ---
    % Convert dB/cm loss at reference frequency to Neper/m
    loss_db_per_m_ref = mzm_params.rf_loss_db_per_cm_at_ghz * 100;
    alpha_np_per_m_ref = loss_db_per_m_ref / (20 * log10(exp(1))); % α in Np/m
    
    % Assume loss scales with sqrt(f) for skin effect
    % α_rf(f) = α_ref * sqrt(|f| / f_ref)
    alpha_rf_f = zeros(size(f_axis));
    non_zero_f_idx = f_axis ~= 0;
    alpha_rf_f(non_zero_f_idx) = alpha_np_per_m_ref * sqrt(abs(f_axis(non_zero_f_idx)) / mzm_params.rf_loss_ref_freq);

    % --- 2. Calculate Propagation Constant Mismatch (delta_beta) ---
    % Δβ(f) = 2*π*f * (n_rf - n_opt) / c
    delta_beta_f = 2 * pi * f_axis * (mzm_params.n_rf - mzm_params.n_opt) / c;

    % --- 3. Combine into Complex Propagation Mismatch (delta_alpha_complex) ---
    delta_alpha_complex = alpha_rf_f + 1j * delta_beta_f;

    % --- 4. Calculate the E/O Transfer Function H_eo(f) ---
    % H(f) = (1 - exp(-Δα(f) * L)) / (Δα(f) * L)
    term = delta_alpha_complex * L;
    
    H_eo = ones(size(f_axis)); % Initialize to 1
    
    non_zero_term_idx = abs(term) > 1e-9;
    H_eo(non_zero_term_idx) = (1 - exp(-term(non_zero_term_idx))) ./ term(non_zero_term_idx);
    
    % Handle the case for f=0 (DC) where term=0. The limit is 1.
    % The initialization H_eo=ones(...) already covers this.
    
    fprintf('   Calculated MZM E/O response (BW mismatch, RF loss). 3dB BW ~ %.1f GHz\n', find_3db_bw(f_axis, H_eo)/1e9);
end

function bw = find_3db_bw(f, H)
    % Robust 3-dB bandwidth for FFT-ordered frequency axis.
    % Returns bw in Hz (positive).

    Hmag = abs(H);
    Hmag(~isfinite(Hmag)) = 0;

    % Use the bin closest to DC (robust even if f==0 not present)
    [~, idx0] = min(abs(f));
    H0 = Hmag(idx0);
    if H0 <= 0
        bw = 0;
        return;
    end

    % Normalize to DC and convert to dB
    Hmag_db = 20*log10(Hmag / H0);

    % Consider only positive frequencies, sorted ascending
    idxp = find(f > 0);
    if isempty(idxp)
        bw = 0;
        return;
    end

    fp = f(idxp);
    Hp = Hmag_db(idxp);

    % Sort by frequency (FFT-ordered axis is not monotonic)
    [fp_sorted, ord] = sort(fp, 'ascend');
    Hp_sorted = Hp(ord);

    % Find first point <= -3 dB
    idx_3db = find(Hp_sorted <= -3, 1, 'first');
    if isempty(idx_3db)
        bw = fp_sorted(end);   % highest positive frequency in provided axis
    else
        bw = fp_sorted(idx_3db);
    end
end
