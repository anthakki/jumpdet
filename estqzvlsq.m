
% ESTQZVLSQ Estimate least-squares quantizer in the zero-variance limit
% 
% [M, COST]= ESTQZVLSQ(X, W, ML, MU) finds M in the interval [ML, MU], 
% which minimizes the squared coefficient of variation:
%		COST= MEAN(W.*(X-ROUND(X/M)*M).^2)/M^2
%
% The parameter M corresponds to the maximum likelihood estimate for an
% equiprobable mixture of normal distributions with a mean of K*M and
% variance of V (K taking values in -INF,...,0,1,2,...,INF), in the low
% variance limit V->0.
%
% The problem must be constrained due to the trivial optima at zero and at
% infinity.
%
% Note: the variance can be estimated as VHAT= COST*M*M.
%
% Complexity: O(k*n*log(n)) time and O(n) space.
%
% See also: ESTQZVLSQLV, ESTQZVLD.
