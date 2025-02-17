
% PCDATALSQ Piece data for piecewise-constant last-squares fitting
%
% PDATA= PCDATALSQ(X) computes piece data PDATA of a vector X for piecewise
% constant least-squares fitting.
%
% PDATA= PCDATALSQ(X, W) computes piece data for weighted least-squares
% fitting, where sample X(I) is weighted with weight W(I).
%
% The inputs X and W must be compatible vectors, and the values of X must
% be finite and the values of W must be above zero. For a piece X(I:J),
% the minimizer (weighted mean) is stored in PDATA(J,I) and the residual
% sum of squares is stored in PDATA(I,J) for J > I, while PDATA(I,I) holds
% the samples X(I).
%
% Complexity: O(n^2) time and O(n^2) space.
%
% See also: PCDATALD, PCLENS, PCEST.
