
% PCEST Estimates for piecewise-constant fitting
%
% JHAT= PCEST(PLENS, [], ORDER) computes estimates of indices JHAT for
% piecewise-constant fitting. JHAT(I,N) equals J if the sample X(I) belongs
% to the Jth piece in a curve with ORDER(N) pieces.
%
% [JHAT, YHAT]= PCEST(PLENS, PDATA, ORDER) also computes estimates of the
% function values YHAT(I,N) correspoding to the sample X(I) in an ORDER(N)
% piece curve.% 
%
% JHAT= PCEST(PLENS) and [JHAT, YHAT]= PCEST(PLENS, PDATA) are as above,
% but assume ORDER= INF.
%
% Complexity: O(k*n) time and O(k*n) space.
%
% See also: PCDATALSQ, PCLENS.
