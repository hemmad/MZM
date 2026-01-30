
function [y_eq, taps_linear, taps_quadratic] = apply_volterra_dd_equalizer(y_rx, eq_params, pam_levels, ideal_training_symbols)
    % Applies a 2nd-Order Volterra Decision Directed Equalizer.
    % This equalizer has both linear taps and quadratic taps to combat
    % non-linear distortion from components like MZM chirp and amplifier memory.
    %
    % y_rx: Received signal at symbol rate
    % eq_params: Struct with equalizer parameters
    %   .nTaps_linear: Number of linear FIR taps
    %   .memory_depth_quadratic: Memory depth for quadratic terms (M)
    %   .mu_linear: Learning rate for linear taps
    %   .mu_quadratic: Learning rate for quadratic taps (often smaller)
    %   .training_symbols: Number of symbols for initial training
    % pam_levels: Ideal normalized PAM levels for decision-making
    % ideal_training_symbols: The first 'nTrain' symbols that were transmitted
    
    % --- Parameter Extraction ---
    N = length(y_rx);
    M_pam = length(pam_levels);
    L = eq_params.nTaps_linear;
    M_quad = eq_params.memory_depth_quadratic;
    mu_lin = eq_params.mu_linear;
    mu_quad = eq_params.mu_quadratic;
    nTrain = eq_params.training_symbols;

    % --- Tap Initialization ---
    taps_linear = zeros(L, 1);
    taps_linear(ceil(L/2)) = 1; % Center tap initialization
    
    % Quadratic taps h(i,j) for inputs x(n-i+1)*x(n-j+1)
    % We only need to store the upper triangle since x(i)x(j) = x(j)x(i)
    taps_quadratic = zeros(M_quad, M_quad);
    
    % --- Buffer and Register Initialization ---
    y_eq = zeros(size(y_rx));
    reg = zeros(L, 1); % Input register for FIR filter
    estimated_levels = zeros(M_pam, 1);
    level_counts = zeros(M_pam, 1);

    % --- Main Adaptation Loop ---
    for n = 1:N
        % Update register with new received sample
        reg = [y_rx(n); reg(1:end-1)];
        
        % --- Filter Output Calculation ---
        % 1. Linear Part
        y_lin = taps_linear' * reg;
        
        % 2. Quadratic Part
        y_quad = 0;
        reg_quad = reg(1:M_quad); % Use the first M_quad samples for quadratic part
        for i = 1:M_quad
            for j = i:M_quad % Loop over upper triangle to avoid redundant calcs
                if i == j
                    % Diagonal terms
                    y_quad = y_quad + taps_quadratic(i, j) * reg_quad(i) * reg_quad(j);
                else
                    % Off-diagonal terms (count them twice)
                    y_quad = y_quad + 2 * taps_quadratic(i, j) * reg_quad(i) * reg_quad(j);
                end
            end
        end

        % Total Equalizer Output
        y_eq(n) = y_lin + y_quad;
        
        % --- Error Calculation (Identical to LMS_DD) ---
        if n <= nTrain
            % Training Phase: Use known ideal symbols
            ideal_symbol_val = ideal_training_symbols(n);
            [~, ideal_idx] = min(abs(pam_levels - ideal_symbol_val));
            decision = ideal_symbol_val;
            error = decision - y_eq(n);
            
            % Learn the output levels for the DD phase
            estimated_levels(ideal_idx) = estimated_levels(ideal_idx) + y_eq(n);
            level_counts(ideal_idx) = level_counts(ideal_idx) + 1;
        else
            % Decision-Directed Phase: Use decisions
            if n == nTrain + 1
                level_counts(level_counts == 0) = 1; % Avoid division by zero
                estimated_levels = estimated_levels ./ level_counts;
            end
            
            [~, decision_idx] = min(abs(y_eq(n) - estimated_levels));
            error = estimated_levels(decision_idx) - y_eq(n);
        end
        
        % --- LMS Tap Update Rule ---
        % 1. Update Linear Taps
        taps_linear = taps_linear + mu_lin * error * reg;
        
        % 2. Update Quadratic Taps
        % The learning rate for the quadratic part is often much smaller because
        % the input products (reg_quad(i) * reg_quad(j)) can be much larger
        % in magnitude than the linear inputs.
        for i = 1:M_quad
            for j = i:M_quad
                update_val = mu_quad * error * reg_quad(i) * reg_quad(j);
                if i == j
                     taps_quadratic(i,j) = taps_quadratic(i,j) + update_val;
                else
                     taps_quadratic(i,j) = taps_quadratic(i,j) + 2 * update_val;
                end
            end
        end
    end
end
