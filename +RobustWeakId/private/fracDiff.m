function dx = fracDiff(x, d)
%FRACDIFF Fractional differencing procedure.
%   dx = FRACDIFF(x, d) computes the fractionally differenced series
%   dx = (1-L)^d x using a filter.
%
%   Input:
%       x - Numeric matrix (n x 1) time series.
%       d - Scalar fractional differencing parameter.
%
%   Output:
%       dx - Fractionally differenced series.

arguments
    x (:,1) double
    d (1,1) double
end

n = size(x, 1);
seq = (1:1:n-1)';
b = (seq - d - 1) ./ seq;
b = [1; cumprod(b)];
dx = filter(b, 1, x);

end
