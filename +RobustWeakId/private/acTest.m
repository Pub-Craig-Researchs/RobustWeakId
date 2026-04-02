function [h, pv, Qstat, cv] = acTest(x, SL)
%ACTEST Performs serial correlation tests (Q-test variant).
%
%   Input:
%       x  - Numeric vector of residuals.
%       SL - Significance level (e.g., 0.05).
%
%   Output:
%       h     - Boolean hypothesis result (1 if reject H0, i.e., pv < SL).
%       pv    - P-value of the test.
%       Qstat - Test statistic.
%       cv    - Critical value.

arguments
    x (:,1) double
    SL (1,1) double
end

n = length(x);
mx = mean(x);

m = 30; % Bandwidth parameter (lag length)
k0 = (1:1:m)';
q = 2.4;

gamma = nan(m, 1);
tau = nan(m, 1);

% Calculate gamma and tau for lags 1 to m
for k = 1:m
    tmp1 = x(k+1:n) - mx;
    tmp2 = x(1:n-k) - mx;
    tmp = tmp1 .* tmp2;

    gamma(k) = sum(tmp) / length(tmp);
    tau(k) = sum(tmp.^2) / length(tmp);
end

rhor2 = gamma.^2 ./ tau;
Qstatm = n * cumsum(rhor2);

% Data-driven penalty term selection
maxro = sqrt(n) * max(sqrt(rhor2));
if (maxro <= sqrt(q * log(n)))
    pin = log(n);
else
    pin = 2;
end

Lp = Qstatm - k0 * pin;
[~, p_opt] = max(Lp);
Qstat = Qstatm(p_opt);

% P-value and Critical Value
pv = 1 - chi2cdf(Qstat, 1);
cv = chi2inv(1 - SL, 1);

% Decision: h=1 means rejection (weak identification/serial correlation present?)
% Note: The test is likely checking for *no* serial correlation in residuals.
% If pv < SL, we reject the null of no serial correlation.
h = (pv < SL);

end
