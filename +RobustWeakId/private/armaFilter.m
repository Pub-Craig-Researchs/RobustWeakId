function et = armaFilter(data, alpha, beta)
%ARMAFILTER Filters data using ARMA structure coefficients.
%   et = ARMAFILTER(data, alpha, beta) applies the filter defined by the
%   expansion of the ARMA terms.
%
%   If beta == 0, the filter is simply (1 - alpha*L).
%   Otherwise, it computes the full coefficient expansion.
%
%   Input:
%       data  - Numeric vector.
%       alpha - Scalar.
%       beta  - Scalar.
%
%   Output:
%       et - Filtered data.

arguments
    data (:,1) double
    alpha (1,1) double
    beta (1,1) double
end

if beta == 0
    % Optimization for common case: simple AR(1)-like structure
    % When beta=0, the legacy formula:
    % coeff = -(alpha+0)*(-0)^(seq-1)
    % seq=1 -> (-alpha)*1 = -alpha
    % seq>1 -> 0
    % So coeffs are [1; -alpha]
    et = filter([1; -alpha], 1, data);
else
    n = length(data);
    seq = (1:1:n-1)';

    % Check for decay to optimize convolution length?
    % For strict reproduction of legacy code which uses full N, we effectively keep N.
    % However, if (-beta) is small, this decays fast.
    % To be safe and identical to legacy:
    coeff = -(alpha + beta) * (-beta).^(seq - 1);
    coeff = [1; coeff];

    et = filter(coeff, 1, data);
end

end
