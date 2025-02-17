
% ESTQZVLD Estimate least-deviations quantizer in the zero-variance limit
% 
% [M, COST]= ESTQZVLD(X, W, ML, MU) finds M in the interval [ML, MU], which
% minimizes the weighted coefficient of mean deviation:
%		COST= MEAN(W.*ABS(X-ROUND(X/M)*M))/M
%
% The discussion in ESTQZVLD applies, when Laplace distribution, median,
% and absolute deviations are used in the place of normal distribution,
% mean, and variance, respectively.
%
% Note: the mean absolute deviation can be estimated as COST*M.
%
% Complexity: O(k*n^2) time and O(n) space.
% 
% See also: ESTQZVLSQ, ESTQZVLDLV.
