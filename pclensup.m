
% PCLENSUP Piece lengths for piecewise-constant upwards monotone fitting
%
% [PLENS, COSTS]= PCLENSUP(PDATA, ORDER) computes optimal piece lengths for
% piecewise-constant upwards (increasing) monone ftting, for up to ORDER
% number of pieces.
%
% [PLENS, COSTS]= PCLENSUP(PDATA) assumes ORDER= INF.
%
% See PCDATALSQ for description of PDATA, and PCLENS for description of the
% outputs.
%
% Complexity: O(k*n^2) time and O(k*n^2) space.
%
% See also: PCDATALSQ, PCLENS, PCEST.
