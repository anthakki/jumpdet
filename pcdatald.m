
% PCDATALD Piece data for piecewise-constant least-deviations fitting
%
% PDATA= PCDATALD(X) computes piece data PDATA for piecewise constant
% fitting in least-deviations sense.
%
% PDATA= PCDATALD(X, W) does the same for a weighted problem.
%
% See PCDATALSQ for description of PDATA, X, and W. When the minimizer
% (median) is not unique, weighted mean of the candidates is selected.
%
% Complexity: O(n^2*log(n)) or O(n^3*log(n)) time and O(n^2) space.
%
% See also: PCDATALSQ, PCLENS, PCEST.
