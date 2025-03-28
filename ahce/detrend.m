function [Fluct, Mx, LinTren, QuaTren] = detrend(X1, Y1, VAL, TrModel)
    % Ensure TrModel is defined, default is 1 (linear)
    if nargin < 4
        TrModel = 1;
    end

    % Calculate the mean of VAL
    Mx = mean(VAL);

    [n, m] = size([X1, Y1, VAL]);

    %% Linear Trend Model
    SL = [ones(n, 1), X1, Y1];
    ATDL = SL \ VAL;  % Solve for linear regression coefficients
    LinTren = ATDL;
    MLin = SL * ATDL;  % Linear trend values

    %% Quadratic Trend Model
    S = [ones(n, 1), X1, Y1, X1.^2, Y1.^2, X1 .* Y1];
    ATD = S \ VAL;  % Solve for quadratic regression coefficients
    MPol = S * ATD;  % Quadratic trend values
    QuaTren = ATD;

    %% Select Trend Model
    if TrModel == 0
        % Constant trend (mean)
        Fluct = VAL - Mx;
    elseif TrModel == 2
        % Quadratic trend
        Fluct = VAL - MPol;
    else
        % Linear trend (default)
        Fluct = VAL - MLin;
    end
end

