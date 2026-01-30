function [y_eq, taps] = apply_lms_dd_equalizer(y_rx, eq_params, pam_levels, ideal_training_symbols)
    % Applies a LMS Decision Directed Equalizer with a proper training phase.
    % y_rx: Received signal at symbol rate
    % eq_params: Struct with nTaps, mu, training_symbols
    % pam_levels: Ideal normalized PAM levels [0, 1/3, 2/3, 1] for decision
    % ideal_training_symbols: The first 'nTrain' symbols that were transmitted
    
    %% MODIFICATION: Complete overhaul of the EQ logic for robustness.
    
    N = length(y_rx);
    M = length(pam_levels);
    nTaps = eq_params.nTaps;
    mu = eq_params.mu;
    nTrain = eq_params.training_symbols;
    
    taps = zeros(nTaps, 1);
    taps(ceil(nTaps/2)) = 1; % Center tap initialization
    
    y_eq = zeros(size(y_rx));
    reg = zeros(nTaps, 1); % Input register for FIR filter
    
    % Variables for robust decision-making
    estimated_levels = zeros(M, 1);
    level_counts = zeros(M, 1);

    for n = 1:N
        % Update register with new received sample
        reg = [y_rx(n); reg(1:end-1)];
        
        % Filter output (the equalized sample)
        y_eq(n) = taps' * reg;
        
        % --- Training Phase ---
        if n <= nTrain
            % Use the known ideal transmitted symbols to calculate the error.
            % This provides a much more stable convergence.
            
            % Find the index of the ideal symbol for this time step.
            ideal_symbol_val = ideal_training_symbols(n);
            [~, ideal_idx] = min(abs(pam_levels - ideal_symbol_val));
            
            % The "decision" is the ideal symbol value.
            decision = ideal_symbol_val;
            
            % Calculate the error for tap update.
            error = decision - y_eq(n);
            
            % During training, also learn the output levels of the equalizer.
            % This is crucial for making decisions after the training period.
            estimated_levels(ideal_idx) = estimated_levels(ideal_idx) + y_eq(n);
            level_counts(ideal_idx) = level_counts(ideal_idx) + 1;
            
        % --- Decision-Directed Phase ---
        else
            % After training, we no longer know the ideal symbols.
            % We must make decisions based on the equalized signal itself.
            
            % Finalize the estimated levels at the end of training.
            if n == nTrain + 1
                % Avoid division by zero if a symbol level was not seen during training.
                level_counts(level_counts == 0) = 1;
                estimated_levels = estimated_levels ./ level_counts;
            end
            
            % Make a decision by finding the closest learned level.
            [~, decision_idx] = min(abs(y_eq(n) - estimated_levels));
            decision_val_norm = pam_levels(decision_idx);
            
            % The error is the difference between the decided level's ideal value
            % and the actual equalizer output.
            error = estimated_levels(decision_idx) - y_eq(n);
        end
        
        % LMS Tap Update Rule
        taps = taps + mu * error * reg;
    end
    return
end